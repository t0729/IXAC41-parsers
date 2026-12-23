// IXAC41（推計震度分布図BUFR）GeoJSON変換 Rust最適化版。
//
// parse_geojson(data: &[u8]) -> String  GeoJSON文字列を返す（震度ごとに
// MultiPolygonへ集約、欠測nullは除外、座標は小数6桁固定）。
// BUFRバイト列を直接読み、中間表現を経由しない。
// JSON変換は含まない（純粋版は ixac41.rs）。単体で動作する。
// 出力は Python 版（ixac41_geojson.py）と文字列まで完全一致する。
// CLI: ixac41_rs_geojson <file> / ixac41_rs_geojson --bench <file> [runs]
// （--bench はGeoJSON変換を warmup 3回+runs回測定）
// 電文の長さが第0節の全長と違う場合、読み取りが電文の末尾を越える場合、
// メッシュ番号が範囲外の場合は {"status": "error"} を返す。
// ビルド: rustc -O -C target-cpu=native ixac41_geojson.rs -o ixac41_rs_geojson
//
// 最適化ポイント:
// - 固定構造で直接読む、intensityTable と訓練フラグ〜
//   マグニチュードは読み飛ばす
// - ビット読みは64bitアキュムレータ、4分の1メッシュは13ビット一括
// - メッシュコード文字列は作らず、格子番号を整数演算で直接求める。
//   座標文字列は格子番号ごとに有限種類（最大41305種）しかないので、
//   const fn でコンパイル時に全種類を事前計算してテーブル化する
//   （実行時の初期化コストはなく、純粋版のバイナリには含まれない）
// - 1パス目でメッシュを詰めた整数（震度・緯度格子・経度格子）として
//   保持しつつ震度ごとの出力バイト数を数え、出力全体を正確な
//   サイズで1回だけ確保する。2パス目で震度ごとの書き込み位置へ
//   ポリゴンを直接書く（グループ別バッファの再確保も、最後の
//   結合コピーもない）。ポリゴンは先頭カンマ込みで書き、
//   各Featureの先頭ポリゴンのカンマを後で '[' に書き換える
// - グループ化は震度の生値を添字にした配列127本（欠測127は除外）

const ERROR: &str = "{\"status\": \"error\"}";

fn intensity_str(i: usize) -> String {
    format!("{}.{}", i / 10, i % 10)
}

struct BitReader<'a> {
    data: &'a [u8],
    idx: usize,
    acc: u64,
    accbits: u32,
    end: usize, // 末尾の "7777" の直前のビット位置
}

impl BitReader<'_> {
    /// 残りが bits ビット以上あるか。read / skip の前に必ず確認する
    #[inline]
    fn has(&self, bits: u32) -> bool {
        self.idx * 8 - self.accbits as usize + bits as usize <= self.end
    }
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

// (half<<3)|quarter -> 3次メッシュ内の格子オフセット。
// half・quarter は 1=南西, 2=南東, 3=北西, 4=北東。
// 緯度は7.5秒単位（=1/480度）、経度は11.25秒単位（=1/320度）の
// 格子番号で扱う（標準地域メッシュ / JIS X 0410）。
const DLAT: [i32; 64] = {
    let mut table = [0i32; 64];
    let mut h: i32 = 1;
    while h <= 4 {
        let mut q: i32 = 1;
        while q <= 4 {
            table[((h << 3) | q) as usize] = ((h - 1) / 2) * 2 + (q - 1) / 2;
            q += 1;
        }
        h += 1;
    }
    table
};
const DLON: [i32; 64] = {
    let mut table = [0i32; 64];
    let mut h: i32 = 1;
    while h <= 4 {
        let mut q: i32 = 1;
        while q <= 4 {
            table[((h << 3) | q) as usize] = ((h - 1) % 2) * 2 + (q - 1) % 2;
            q += 1;
        }
        h += 1;
    }
    table
};

// 座標文字列テーブル。格子番号は
// 1次(7bit)*320 + 2次(4bit)*40 + 3次(4bit)*4 + オフセット(0..3)
// で最大41303、+1した側も含めて41305種しかない。
// 緯度は小数6桁固定で最大9バイト（整数部1〜2桁）、
// 経度は常に10バイト（整数部3桁）。
const fn fmt_micro_const(buf: &mut [u8], micro: i32) -> usize {
    let (mut ip, fp) = (micro / 1000000, micro % 1000000);
    let mut tmp = [0u8; 4];
    let mut tn = 0;
    loop {
        tmp[tn] = b'0' + (ip % 10) as u8;
        tn += 1;
        ip /= 10;
        if ip == 0 {
            break;
        }
    }
    let mut n = 0;
    while tn > 0 {
        tn -= 1;
        buf[n] = tmp[tn];
        n += 1;
    }
    buf[n] = b'.';
    n += 1;
    let mut d = 100000;
    while d >= 1 {
        buf[n] = b'0' + (fp / d % 10) as u8;
        n += 1;
        d /= 10;
    }
    n
}

const LAT_TABLE: ([[u8; 9]; 41305], [u8; 41305]) = {
    let mut table = [[0u8; 9]; 41305];
    let mut lens = [0u8; 41305];
    let mut u = 0usize;
    while u < 41305 {
        let micro = ((u as i64 * 1000000 + 240) / 480) as i32;
        lens[u] = fmt_micro_const(&mut table[u], micro) as u8;
        u += 1;
    }
    (table, lens)
};
const LAT_COORD: [[u8; 9]; 41305] = LAT_TABLE.0;
const LAT_LEN: [u8; 41305] = LAT_TABLE.1;
const LON_COORD: [[u8; 10]; 41305] = {
    let mut table = [[0u8; 10]; 41305];
    let mut u = 0usize;
    while u < 41305 {
        fmt_micro_const(&mut table[u], 100000000 + u as i32 * 3125);
        u += 1;
    }
    table
};

// 先頭カンマ込みポリゴン1件のバイト数。
// ,[[[ 経度,緯度 ],[ 経度2,緯度 ],[ 経度2,緯度2 ],[ 経度,緯度2 ],
// [ 経度,緯度 ]]] で、経度は10バイト固定、緯度だけ長さが変わる。
#[inline]
fn poly_len(lat_u: usize) -> usize {
    74 + 3 * LAT_LEN[lat_u] as usize + 2 * LAT_LEN[lat_u + 1] as usize
}

// 先頭カンマ込みポリゴン1件を dst に書き、書いたバイト数を返す
#[inline]
fn write_poly(dst: &mut [u8], lat_u: usize, lon_u: usize) -> usize {
    let mut n = 0;
    let put = |dst: &mut [u8], n: &mut usize, s: &[u8]| {
        dst[*n..*n + s.len()].copy_from_slice(s);
        *n += s.len();
    };
    put(dst, &mut n, b",[[[");
    put(dst, &mut n, &LON_COORD[lon_u]);
    dst[n] = b',';
    n += 1;
    put(dst, &mut n, &LAT_COORD[lat_u][..LAT_LEN[lat_u] as usize]);
    put(dst, &mut n, b"],[");
    put(dst, &mut n, &LON_COORD[lon_u + 1]);
    dst[n] = b',';
    n += 1;
    put(dst, &mut n, &LAT_COORD[lat_u][..LAT_LEN[lat_u] as usize]);
    put(dst, &mut n, b"],[");
    put(dst, &mut n, &LON_COORD[lon_u + 1]);
    dst[n] = b',';
    n += 1;
    put(dst, &mut n, &LAT_COORD[lat_u + 1][..LAT_LEN[lat_u + 1] as usize]);
    put(dst, &mut n, b"],[");
    put(dst, &mut n, &LON_COORD[lon_u]);
    dst[n] = b',';
    n += 1;
    put(dst, &mut n, &LAT_COORD[lat_u + 1][..LAT_LEN[lat_u + 1] as usize]);
    put(dst, &mut n, b"],[");
    put(dst, &mut n, &LON_COORD[lon_u]);
    dst[n] = b',';
    n += 1;
    put(dst, &mut n, &LAT_COORD[lat_u][..LAT_LEN[lat_u] as usize]);
    put(dst, &mut n, b"]]]");
    n
}

pub fn parse_geojson(data: &[u8]) -> String {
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
    let section1_octet =
        ((data[8] as usize) << 16) | ((data[9] as usize) << 8) | data[10] as usize;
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
    let mut widths = [0u32; 4];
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
    let mut r = BitReader {
        data,
        idx: s4 + 4,
        acc: 0,
        accbits: 0,
        end: (n - 4) * 8,
    };
    if !r.has(widths[0]) {
        return ERROR.to_string();
    }
    let table_bits = r.read(widths[0]) * 27;
    if !r.has(table_bits) {
        return ERROR.to_string();
    }
    r.skip(table_bits);
    // 訓練フラグ〜マグニチュードはGeoJSONに出さないので読み飛ばす
    let skip_bits = 7 + 12 + 4 + 6 + 5 + 6 + 10 + 15 + 16 + 14 + 7
        + if has_aux { 7 + 10 + 16 + 13 } else { 0 };
    if !r.has(skip_bits + widths[1]) {
        return ERROR.to_string();
    }
    r.skip(skip_bits);

    // 1パス目: メッシュを詰めた整数で保持し、震度ごとの
    // 出力バイト数を数える（欠測127は除外）
    let est = ((n - 4 - r.idx) * 8 + r.accbits as usize) / 13;
    let mut recs: Vec<u64> = Vec::with_capacity(est);
    let mut counts = [0usize; 127];
    let mut sizes = [0usize; 127];
    let n_mesh2 = r.read(widths[1]);
    for _ in 0..n_mesh2 {
        if !r.has(22 + widths[2]) {
            return ERROR.to_string();
        }
        let (p1_lat, p1_lon) = (r.read(7) as i32, r.read(7) as i32);
        let (p2_lat, p2_lon) = (r.read(4) as i32, r.read(4) as i32);
        if p1_lat > 99 || p1_lon > 99 || p2_lat > 9 || p2_lon > 9 {
            return ERROR.to_string();
        }
        let lat_base = p1_lat * 320 + p2_lat * 40;
        let lon_base = p1_lon * 320 + p2_lon * 40;
        let n_mesh3 = r.read(widths[2]);
        for _ in 0..n_mesh3 {
            if !r.has(8 + widths[3]) {
                return ERROR.to_string();
            }
            let (p3_lat, p3_lon) = (r.read(4) as i32, r.read(4) as i32);
            let n_quarter = r.read(widths[3]);
            if p3_lat > 9 || p3_lon > 9 || !r.has(n_quarter * 13) {
                return ERROR.to_string();
            }
            let lat3 = lat_base + p3_lat * 4;
            let lon3 = lon_base + p3_lon * 4;
            // 最内ループはアキュムレータをローカルに移して直接触る
            let (mut idx, mut acc, mut accbits) = (r.idx, r.acc, r.accbits);
            for _ in 0..n_quarter {
                while accbits < 13 {
                    acc = (acc << 8) | data[idx] as u64;
                    idx += 1;
                    accbits += 8;
                }
                accbits -= 13;
                let v = ((acc >> accbits) & 8191) as u32;
                acc &= if accbits > 0 {
                    (1u64 << accbits) - 1
                } else {
                    0
                };
                let raw = (v & 127) as usize;
                if raw == 127 {
                    continue;
                }
                let key = (v >> 7) as usize;
                let lat_u = (lat3 + DLAT[key]) as usize;
                let lon_u = (lon3 + DLON[key]) as usize;
                recs.push(raw as u64 | (lat_u as u64) << 7 | (lon_u as u64) << 23);
                counts[raw] += 1;
                sizes[raw] += poly_len(lat_u);
            }
            r.idx = idx;
            r.acc = acc;
            r.accbits = accbits;
        }
    }

    // 出力全体を正確なサイズで確保し、Featureの定型部分と
    // 震度ごとの書き込み位置を決める。ポリゴン領域は先頭カンマ込みの
    // サイズで確保し、coordinates の '[' は後で書き換える。
    const HEAD: &[u8] = b"{\"type\":\"FeatureCollection\",\"features\":[";
    const FEAT_HEAD: &[u8] = b"{\"type\":\"Feature\",\"properties\":{\"intensity\":";
    const FEAT_MID: &[u8] =
        b"},\"geometry\":{\"type\":\"MultiPolygon\",\"coordinates\":";
    let mut total = HEAD.len() + "]}".len();
    let mut n_feat = 0;
    for raw in 0..127 {
        if counts[raw] == 0 {
            continue;
        }
        n_feat += 1;
        total += FEAT_HEAD.len()
            + intensity_str(raw).len()
            + FEAT_MID.len()
            + sizes[raw]
            + "]}}".len();
    }
    if n_feat > 1 {
        total += n_feat - 1; // Feature間のカンマ
    }
    let mut buf = vec![0u8; total];
    let mut pos = 0;
    let put = |buf: &mut [u8], pos: &mut usize, s: &[u8]| {
        buf[*pos..*pos + s.len()].copy_from_slice(s);
        *pos += s.len();
    };
    put(&mut buf, &mut pos, HEAD);
    let mut cursors = [0usize; 127];
    let mut starts = [0usize; 127];
    let mut first = true;
    for raw in (0..=126usize).rev() {
        if counts[raw] == 0 {
            continue;
        }
        if !first {
            buf[pos] = b',';
            pos += 1;
        }
        first = false;
        put(&mut buf, &mut pos, FEAT_HEAD);
        put(&mut buf, &mut pos, intensity_str(raw).as_bytes());
        put(&mut buf, &mut pos, FEAT_MID);
        cursors[raw] = pos;
        starts[raw] = pos;
        pos += sizes[raw];
        put(&mut buf, &mut pos, b"]}}");
    }
    put(&mut buf, &mut pos, b"]}");

    // 2パス目: 震度ごとの位置へポリゴンを直接書く
    for &rec in &recs {
        let raw = (rec & 127) as usize;
        let lat_u = ((rec >> 7) & 0xffff) as usize;
        let lon_u = (rec >> 23) as usize;
        let c = cursors[raw];
        cursors[raw] = c + write_poly(&mut buf[c..], lat_u, lon_u);
    }
    // 先頭ポリゴンのカンマを coordinates の '[' に書き換える
    for raw in 0..127 {
        if counts[raw] > 0 {
            buf[starts[raw]] = b'[';
        }
    }
    // buf は ASCII のみなので UTF-8 として正しい
    unsafe { String::from_utf8_unchecked(buf) }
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
        bench_one("geojson", runs, || parse_geojson(&data));
    } else {
        print!("{}", parse_geojson(&data));
    }
}
