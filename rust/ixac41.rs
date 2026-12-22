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
// - ビット読みは64bitアキュムレータ、4分の1メッシュは13ビット一括
// - メッシュコードは文字列を作らず10バイト固定長で
//   グループ別 Vec<u8> に直接書き込む（unsafeなし）
// - グループ化は震度の生値を添字にした配列128本
//
// 時刻はBUFR内UTC→+9時間してJST。M127は "8+"、0は null。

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

fn append_jst(out: &mut String, mut y: i32, mut mo: i32, mut d: i32,
              mut h: i32, mi: i32) {
    h += 9;
    if h >= 24 {
        h -= 24;
        let dim = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
            [(mo - 1) as usize]
            + i32::from(mo == 2 && y % 4 == 0 && (y % 100 != 0 || y % 400 == 0));
        d += 1;
        if d > dim {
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

struct BitReader<'a> {
    data: &'a [u8],
    idx: usize,
    acc: u64,
    accbits: u32,
}

impl BitReader<'_> {
    #[inline]
    fn read(&mut self, bits: u32) -> u32 {
        while self.accbits < bits {
            self.acc = (self.acc << 8) | self.data[self.idx] as u64;
            self.idx += 1;
            self.accbits += 8;
        }
        self.accbits -= bits;
        let v = ((self.acc >> self.accbits) & ((1u64 << bits) - 1)) as u32;
        self.acc &= if self.accbits > 0 {
            (1u64 << self.accbits) - 1
        } else {
            0
        };
        v
    }
    #[inline]
    fn skip(&mut self, mut bits: u32) {
        if bits <= self.accbits {
            self.accbits -= bits;
            self.acc &= if self.accbits > 0 {
                (1u64 << self.accbits) - 1
            } else {
                0
            };
            return;
        }
        bits -= self.accbits;
        self.acc = 0;
        self.accbits = 0;
        self.idx += (bits >> 3) as usize;
        bits &= 7;
        if bits > 0 {
            self.acc = (self.data[self.idx] & ((1u16 << (8 - bits)) - 1) as u8)
                as u64;
            self.idx += 1;
            self.accbits = 8 - bits;
        }
    }
}

pub fn parse_data(data: &[u8]) -> String {
    let n = data.len();
    if n < 8 || &data[..4] != b"BUFR" || &data[n - 4..] != b"7777" {
        return "{\"status\": \"error\"}".to_string();
    }
    let section1_octet =
        ((data[8] as usize) << 16) | ((data[9] as usize) << 8) | data[10] as usize;
    let center = if data[13] == 34 { "気象庁" } else { "不明" };
    let s3 = 8 + section1_octet;
    let section3_octet = ((data[s3] as usize) << 16)
        | ((data[s3 + 1] as usize) << 8)
        | data[s3 + 2] as usize;
    let mut widths = [0u32; 4];
    let mut n_widths = 0;
    let mut has_aux = false;
    let mut i = s3 + 7;
    while i < s3 + section3_octet - 1 {
        let v = ((data[i] as u32) << 8) | data[i + 1] as u32;
        let (f, x, y) = (v >> 14, (v >> 8) & 0x3f, v & 0xff);
        if f == 1 && y == 0 {
            let nv = ((data[i + 2] as u32) << 8) | data[i + 3] as u32;
            widths[n_widths] = if nv & 0xff == 2 { 16 } else { 8 };
            n_widths += 1;
        } else if f == 0 && x == 8 && y == 194 {
            has_aux = true;
        }
        i += 2;
    }
    let mut r = BitReader {
        data,
        idx: s3 + section3_octet + 4,
        acc: 0,
        accbits: 0,
    };
    let table_bits = r.read(widths[0]) * 27;
    r.skip(table_bits);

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

    let est = ((n - 4 - r.idx) * 8 + r.accbits as usize) / 13;
    let mut groups: Vec<Vec<u8>> =
        (0..128).map(|_| Vec::with_capacity(est * 14 / 16)).collect();
    let mut code_buf = [0u8; 10];
    let n_mesh2 = r.read(widths[1]);
    for _ in 0..n_mesh2 {
        let (p1_lat, p1_lon) = (r.read(7), r.read(7));
        code_buf[0] = b'0' + (p1_lat / 10) as u8;
        code_buf[1] = b'0' + (p1_lat % 10) as u8;
        code_buf[2] = b'0' + (p1_lon / 10) as u8;
        code_buf[3] = b'0' + (p1_lon % 10) as u8;
        code_buf[4] = b'0' + r.read(4) as u8;
        code_buf[5] = b'0' + r.read(4) as u8;
        let n_mesh3 = r.read(widths[2]);
        for _ in 0..n_mesh3 {
            code_buf[6] = b'0' + r.read(4) as u8;
            code_buf[7] = b'0' + r.read(4) as u8;
            let n_quarter = r.read(widths[3]);
            for _ in 0..n_quarter {
                let v = r.read(13);
                code_buf[8] = b'0' + (v >> 10) as u8;
                code_buf[9] = b'0' + ((v >> 7) & 7) as u8;
                let g = &mut groups[(v & 127) as usize];
                if !g.is_empty() {
                    g.extend_from_slice(b", ");
                }
                g.push(b'"');
                g.extend_from_slice(&code_buf);
                g.push(b'"');
            }
        }
    }

    let total: usize = 512 + groups.iter().map(|g| g.len() + 40).sum::<usize>();
    let mut out = String::with_capacity(total);
    out.push_str("{\"issue\": {\"creationCenter\": \"");
    out.push_str(center);
    out.push_str("\", \"dateTime\": \"");
    append_jst(&mut out, 2000 + data[20] as i32, data[21] as i32,
               data[22] as i32, data[23] as i32, data[24] as i32);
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
    let mut first = true;
    for raw in (0..=126usize).rev() {
        if groups[raw].is_empty() {
            continue;
        }
        if !first {
            out.push_str(", ");
        }
        first = false;
        out.push_str("{\"intensity\": ");
        out.push_str(&intensity_str(raw));
        out.push_str(", \"codes\": [");
        // groups は ASCII のみなので UTF-8 として正しい
        out.push_str(unsafe { std::str::from_utf8_unchecked(&groups[raw]) });
        out.push_str("]}");
    }
    if !groups[127].is_empty() {
        if !first {
            out.push_str(", ");
        }
        out.push_str("{\"intensity\": null, \"codes\": [");
        out.push_str(unsafe { std::str::from_utf8_unchecked(&groups[127]) });
        out.push_str("]}");
    }
    out.push_str("]}");
    out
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
