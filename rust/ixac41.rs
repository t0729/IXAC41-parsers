// IXAC41（推計震度分布図BUFR）専用パーサー Rust最適化版。
//
// parse_data(data: &[u8]) -> String  JSON文字列を返す。
// BUFRバイト列を直接読み、中間表現を経由しない。
// GeoJSON変換は含まない（GeoJSON版は ixac41_geojson.rs）。
// 出力は Python 版（ixac41.py）と文字列まで完全一致。
// CLI: ixac41_rs <file> / ixac41_rs --bench <file> [runs]
// （--bench はJSON変換を warmup 3回+runs回測定）
// ビルド: rustc -O -C target-cpu=native ixac41.rs -o ixac41_rs
//
// 最適化ポイント:
// - 固定構造で直接読む、intensityTable は読み飛ばす
// - ビット読みはビット位置から3バイト読んでシフトするだけ（補充ループなし）
// - 2パス構成。1パス目で13ビット値を取り出しつつ震度別の件数を数え、
//   2パス目で震度ごとに確定した書き込み位置へ直接書く
//   （グループ別バッファの確保と、そこから出力へのコピーをなくす）
// - 1メッシュは「コード10桁 + '", "'」の14バイト固定長
//
// 時刻はBUFR内UTC→+9時間してJST。M127は "8+"、0は null。
// 電文の長さが第0節の全長と違う場合、読み取りが電文の末尾を越える場合、
// メッシュ番号や日時が範囲外の場合は {"status": "error"} を返す。

use std::fmt::Write as _;

fn intensity_str(i: usize) -> String {
    format!("{}.{}", i / 10, i % 10)
}

fn append_hundredths(out: &mut String, v: i32) {
    let (sign, v) = if v < 0 { ("-", -v) } else { ("", v) };
    let (ip, fp) = (v / 100, v % 100);
    if fp == 0 {
        let _ = write!(out, "{}{}.0", sign, ip);
    } else if fp % 10 == 0 {
        let _ = write!(out, "{}{}.{}", sign, ip, fp / 10);
    } else {
        let _ = write!(out, "{}{}.{:02}", sign, ip, fp);
    }
}

fn days_in_month(y: i32, mo: i32) -> i32 {
    [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31][(mo - 1) as usize]
        + i32::from(mo == 2 && y % 4 == 0 && (y % 100 != 0 || y % 400 == 0))
}

/// 実在する日時か
fn valid_time(y: i32, mo: i32, d: i32, h: i32, mi: i32) -> bool {
    y >= 1 && (1..=12).contains(&mo) && d >= 1 && d <= days_in_month(y, mo)
        && h <= 23 && mi <= 59
}

/// 日時は valid_time で確認済みであること
fn append_jst(out: &mut String, mut y: i32, mut mo: i32, mut d: i32,
              mut h: i32, mi: i32) {
    h += 9;
    if h >= 24 {
        h -= 24;
        d += 1;
        if d > days_in_month(y, mo) {
            d = 1;
            mo += 1;
            if mo > 12 {
                mo = 1;
                y += 1;
            }
        }
    }
    let _ = write!(out, "{:04}-{:02}-{:02} {:02}:{:02}", y, mo, d, h, mi);
}

const ERROR: &str = "{\"status\": \"error\"}";

struct BitReader<'a> {
    data: &'a [u8],
    pos: usize, // ビット位置
    end: usize, // 末尾の "7777" の直前のビット位置
}

impl BitReader<'_> {
    /// 残りが bits ビット以上あるか。read の前に必ず確認する
    #[inline]
    fn has(&self, bits: usize) -> bool {
        self.pos + bits <= self.end
    }
    /// bits（最大16）ビット読む。末尾に "7777" があるので3バイト読んでも範囲内
    #[inline]
    fn read(&mut self, bits: usize) -> u32 {
        let i = self.pos >> 3;
        let b = &self.data[i..i + 3];
        let w = ((b[0] as u32) << 16) | ((b[1] as u32) << 8) | b[2] as u32;
        let v = (w >> (24 - (self.pos & 7) - bits)) & ((1 << bits) - 1);
        self.pos += bits;
        v
    }
}

/// 1パス目の結果
struct Meshes {
    values: Vec<u16>,             // 4分の1メッシュごとの13ビット値
    blocks: Vec<([u8; 8], u32)>,  // 3次メッシュごとの (コード先頭8桁, 件数)
    counts: [usize; 128],         // 震度の生値ごとの件数
}

fn digits2(v: u32) -> [u8; 2] {
    [b'0' + (v / 10) as u8, b'0' + (v % 10) as u8]
}

/// 1パス目: 全メッシュを展開する。電文が壊れていれば None
fn decode(r: &mut BitReader, widths: &[usize; 4]) -> Option<Meshes> {
    let est = r.end.saturating_sub(r.pos) / 13;
    let mut values = Vec::with_capacity(est);
    let mut blocks = Vec::with_capacity(est / 12 + 16);
    let mut counts = [0usize; 128];
    if !r.has(widths[1]) {
        return None;
    }
    let n_mesh2 = r.read(widths[1]);
    for _ in 0..n_mesh2 {
        if !r.has(22 + widths[2]) {
            return None;
        }
        let (lat1, lon1) = (r.read(7), r.read(7));
        let (lat2, lon2) = (r.read(4), r.read(4));
        if lat1 > 99 || lon1 > 99 || lat2 > 9 || lon2 > 9 {
            return None;
        }
        let mut head = [b'0'; 8];
        head[..2].copy_from_slice(&digits2(lat1));
        head[2..4].copy_from_slice(&digits2(lon1));
        head[4] += lat2 as u8;
        head[5] += lon2 as u8;
        let n_mesh3 = r.read(widths[2]);
        for _ in 0..n_mesh3 {
            if !r.has(8 + widths[3]) {
                return None;
            }
            let (lat3, lon3) = (r.read(4), r.read(4));
            let n_quarter = r.read(widths[3]);
            if lat3 > 9 || lon3 > 9 || !r.has(n_quarter as usize * 13) {
                return None;
            }
            head[6] = b'0' + lat3 as u8;
            head[7] = b'0' + lon3 as u8;
            blocks.push((head, n_quarter));
            for _ in 0..n_quarter {
                let v = r.read(13);
                values.push(v as u16);
                counts[(v & 127) as usize] += 1;
            }
        }
    }
    Some(Meshes { values, blocks, counts })
}

/// 2パス目: header の後ろに meshes の中身と閉じ括弧を書いて完成させる
fn write_json(header: &str, m: &Meshes) -> String {
    // グループの定型部分は1つ64バイト未満
    let mut out = vec![0u8; header.len() + 128 * 64 + m.values.len() * 14];
    out[..header.len()].copy_from_slice(header.as_bytes());
    let mut p = header.len();

    // グループの先頭部分を書き、コードの書き込み位置を確定する
    // （震度の高い順、欠測は最後）
    let mut pos = [0usize; 128];
    for raw in (0..=126usize).rev().chain(std::iter::once(127)) {
        if m.counts[raw] == 0 {
            continue;
        }
        let intensity = if raw == 127 { "null".to_string() } else { intensity_str(raw) };
        let prefix = format!("{{\"intensity\": {}, \"codes\": [\"", intensity);
        out[p..p + prefix.len()].copy_from_slice(prefix.as_bytes());
        p += prefix.len();
        pos[raw] = p;
        // 最後の '", "'（4バイト）は '"]}, '（5バイト）になる
        p += m.counts[raw] * 14 + 1;
    }

    let mut rest = &m.values[..];
    for (head, n) in &m.blocks {
        let (block, tail) = rest.split_at(*n as usize);
        rest = tail;
        let mut item = *b"0000000000\", \"";
        item[..8].copy_from_slice(head);
        for &v in block {
            item[8] = b'0' + (v >> 10) as u8;
            item[9] = b'0' + ((v >> 7) & 7) as u8;
            let at = &mut pos[(v & 127) as usize];
            out[*at..*at + 14].copy_from_slice(&item);
            *at += 14;
        }
    }

    // 各グループの末尾を閉じる（pos はグループの終端まで進んでいる）
    for raw in 0..128 {
        if m.counts[raw] > 0 {
            out[pos[raw] - 4..pos[raw] + 1].copy_from_slice(b"\"]}, ");
        }
    }
    if !m.values.is_empty() {
        p -= 2; // 最後のグループの ', ' を上書きする
    }
    out[p..p + 2].copy_from_slice(b"]}");
    out.truncate(p + 2);
    // header は str、それ以外は ASCII だけなので UTF-8 として正しい
    unsafe { String::from_utf8_unchecked(out) }
}

pub fn parse_data(data: &[u8]) -> String {
    let n = data.len();
    if n < 8 || &data[..4] != b"BUFR" || &data[n - 4..] != b"7777" {
        return ERROR.to_string();
    }
    if n < 32 {
        return ERROR.to_string();
    }
    // 第0節の全長と合わなければ、欠落や重複がある
    if ((data[4] as usize) << 16) | ((data[5] as usize) << 8) | data[6] as usize != n {
        return ERROR.to_string();
    }
    // 発表時刻は第1節の17オクテット目まで
    let section1_octet =
        ((data[8] as usize) << 16) | ((data[9] as usize) << 8) | data[10] as usize;
    if section1_octet < 17 {
        return ERROR.to_string();
    }
    let center = if data[13] == 34 { "気象庁" } else { "不明" };
    let s3 = 8 + section1_octet;
    if s3 + 11 > n {
        return ERROR.to_string();
    }
    let section3_octet = ((data[s3] as usize) << 16)
        | ((data[s3 + 1] as usize) << 8)
        | data[s3 + 2] as usize;
    let s4 = s3 + section3_octet;
    if s4 + 8 > n {
        return ERROR.to_string();
    }
    let mut widths = [0usize; 4];
    let mut n_widths = 0;
    let mut has_aux = false;
    let mut i = s3 + 7;
    while i + 1 < s4 {
        let v = ((data[i] as u32) << 8) | data[i + 1] as u32;
        let (f, x, y) = (v >> 14, (v >> 8) & 0x3f, v & 0xff);
        if f == 1 && y == 0 {
            // 次の記述子が反復回数: (0,31,1)=8bit, (0,31,2)=16bit, (0,31,3)=8bit
            let nv = if i + 3 < s4 {
                ((data[i + 2] as u32) << 8) | data[i + 3] as u32
            } else {
                0
            };
            if !(0x1f01..=0x1f03).contains(&nv) {
                return ERROR.to_string(); // 幅が分からない
            }
            if n_widths < 4 {
                widths[n_widths] = if nv == 0x1f02 { 16 } else { 8 };
                n_widths += 1;
            }
        } else if f == 0 && x == 8 && y == 194 {
            has_aux = true;
        }
        i += 2;
    }
    if n_widths < 4 {
        return ERROR.to_string();
    }
    let mut r = BitReader { data, pos: (s4 + 4) * 8, end: (n - 4) * 8 };
    // 階級震度テーブル（1件27ビット）は出力しないので読み飛ばす
    if !r.has(widths[0]) {
        return ERROR.to_string();
    }
    let n_table = r.read(widths[0]) as usize;
    r.pos += n_table * 27;
    // 訓練フラグ〜マグニチュードは固定長（102ビット、津波時は+46ビット）
    if !r.has(if has_aux { 148 } else { 102 }) {
        return ERROR.to_string();
    }

    let is_training = r.read(7) == 1;
    let (oy, omo, od) = (r.read(12) as i32, r.read(4) as i32, r.read(6) as i32);
    let (oh, omi) = (r.read(5) as i32, r.read(6) as i32);
    let code = r.read(10);
    let (mut point, mut azimuth, mut distance) = (0, 0, 0);
    if has_aux {
        r.read(7);
        point = r.read(10);
        azimuth = r.read(16);
        distance = r.read(13);
    }
    let lat = r.read(15);
    let lon = r.read(16);
    let depth = r.read(14);
    let mag = r.read(7);

    let (iy, imo, id) = (2000 + data[20] as i32, data[21] as i32, data[22] as i32);
    let (ih, imi) = (data[23] as i32, data[24] as i32);
    if !valid_time(iy, imo, id, ih, imi) || !valid_time(oy, omo, od, oh, omi) {
        return ERROR.to_string();
    }
    let meshes = match decode(&mut r, &widths) {
        Some(m) => m,
        None => return ERROR.to_string(),
    };

    let mut out = String::with_capacity(512);
    out.push_str("{\"issue\": {\"creationCenter\": \"");
    out.push_str(center);
    out.push_str("\", \"dateTime\": \"");
    append_jst(&mut out, iy, imo, id, ih, imi);
    out.push_str("\", \"isTraining\": ");
    out.push_str(if is_training { "true" } else { "false" });
    out.push_str("}, \"earthquake\": {\"originTime\": \"");
    append_jst(&mut out, oy, omo, od, oh, omi);
    out.push_str("\", \"hypocenter\": {\"code\": ");
    if code == 1023 {
        out.push_str("null");
    } else {
        let _ = write!(out, "{}", code);
    }
    out.push_str(", \"latitude\": ");
    if lat == 32767 {
        out.push_str("null");
    } else {
        append_hundredths(&mut out, lat as i32 - 9000);
    }
    out.push_str(", \"longitude\": ");
    if lon == 65535 {
        out.push_str("null");
    } else {
        append_hundredths(&mut out, lon as i32 - 18000);
    }
    out.push_str(", \"depth\": ");
    if depth == 16383 {
        out.push_str("null");
    } else {
        let _ = write!(out, "{}", depth);
    }
    out.push('}');
    if has_aux {
        out.push_str(", \"auxiliary\": {\"pointCode\": ");
        if point == 1023 {
            out.push_str("null");
        } else {
            let _ = write!(out, "{}", point);
        }
        out.push_str(", \"azimuth\": ");
        if azimuth == 65535 {
            out.push_str("null");
        } else {
            append_hundredths(&mut out, azimuth as i32);
        }
        out.push_str(", \"distance\": ");
        if distance == 8191 {
            out.push_str("null");
        } else {
            let _ = write!(out, "{}", distance);
        }
        out.push('}');
    }
    out.push_str(", \"magnitude\": ");
    match mag {
        0 => out.push_str("null"),
        127 => out.push_str("\"8+\""),
        _ => out.push_str(&intensity_str(mag as usize)),
    }
    out.push_str("}, \"meshes\": [");
    write_json(&out, &meshes)
}

fn bench_one(label: &str, runs: usize, mut f: impl FnMut() -> String) {
    let mut result = String::new();
    for _ in 0..3 {
        result = f();
    }
    let mut times = Vec::with_capacity(runs);
    for _ in 0..runs {
        let t0 = std::time::Instant::now();
        result = f();
        times.push(t0.elapsed().as_secs_f64());
    }
    times.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let sum: f64 = times.iter().sum();
    let median = if times.len() % 2 == 1 {
        times[times.len() / 2]
    } else {
        (times[times.len() / 2 - 1] + times[times.len() / 2]) / 2.0
    };
    std::hint::black_box(result.len());
    println!(
        "rust {}: median={:.4}s min={:.4}s avg={:.4}s ({} runs)",
        label,
        median,
        times[0],
        sum / times.len() as f64,
        runs
    );
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let bench = args.len() > 1 && args[1] == "--bench";
    let path = if bench { &args[2] } else { &args[1] };
    let data = std::fs::read(path).expect("read file");
    if bench {
        let runs: usize = if args.len() > 3 {
            args[3].parse().unwrap_or(7)
        } else {
            7
        };
        bench_one("json", runs, || parse_data(&data));
    } else {
        println!("{}", parse_data(&data));
    }
}
