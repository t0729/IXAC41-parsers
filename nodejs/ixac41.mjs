// IXAC41（推計震度分布図BUFR）専用パーサー Node.js / Bun 共通最適化版。
//
// parseData(data: Uint8Array) -> string  JSON文字列を返す。
// BUFRバイト列を直接読む。GeoJSON変換は含まない（GeoJSON版は ixac41_geojson.mjs）。
// 出力は Python 版（ixac41.py）と同じ形式（json.dumps の既定セパレータ ", " / ": "）。
//
// 最適化ポイント:
// - メッシュコードのJS文字列を1つも作らない。出力JSONをUTF-8バイト列として
//   直接組み立て、最後に1回だけ文字列化する（push / join / GC が消える）
// - 2パス構成。1パス目で13ビット値を取り出しつつ震度別の件数を数え、
//   2パス目で震度ごとに確定した書き込み位置へ直接書く
// - 1メッシュは「コード10桁 + '", "'」の14バイト固定長。
//   DataView の 32bit×3 + 16bit×1 の4回のストアで書く
// - ビット読みは状態を持たない「ビット位置から3バイト読んでシフト」方式。
//   アキュムレータの補充ループと、クロージャに捕捉された変数がなくなる
// - 作業バッファはモジュール内で使い回す（足りないときだけ拡張）。
//   処理した最大の電文に合わせたサイズ（入力560KB・出力4.4MBなら約8.5MB）が残る
//
// 時刻はBUFR内UTCなので+9時間してJSTで出す（気象庁仕様No.40102）。
// マグニチュード127は "8+"、0は null。エラー時は {"status": "error"}。
// 電文の長さが第0節の全長と違う場合、読み取りが電文の末尾を越える場合、
// メッシュ番号や日時が範囲外の場合もエラーにする。

const ERROR = '{"status": "error"}';

const PAD2 = [];
for (let i = 0; i < 100; i++) PAD2.push(i < 10 ? "0" + i : "" + i);
// 震度の生値 -> JSON表記（0.1単位、127=欠測）
const INTENSITY = [];
for (let i = 0; i < 127; i++) INTENSITY.push((i / 10 | 0) + "." + (i % 10));
INTENSITY.push("null");
// グループの出力順: 震度の高い順、欠測は最後
const ORDER = [];
for (let raw = 126; raw >= 0; raw--) ORDER.push(raw);
ORDER.push(127);

// 以下のテーブルはリトルエンディアンの32bitストア用
// 2桁の数字（下位16bitが "00"〜"99"）
const DIGITS2 = new Int32Array(100);
for (let i = 0; i < 100; i++)
  DIGITS2[i] = (48 + (i / 10 | 0)) | ((48 + i % 10) << 8);
// 末尾2桁（half, quarter）+ '",'
const SUFFIX = new Int32Array(64);
for (let i = 0; i < 64; i++)
  SUFFIX[i] = (48 + (i >> 3)) | ((48 + (i & 7)) << 8) | (0x22 << 16) | (0x2c << 24);

const counts = new Int32Array(128);
const pos = new Int32Array(128);
let values = new Uint16Array(0);  // 4分の1メッシュごとの13ビット値
let blocks = new Int32Array(0);   // 3次メッシュごとに [先頭4桁, 次の4桁, 件数]
let out = Buffer.alloc(0);
let outView = new DataView(out.buffer);

// 0.01単位の整数を Python json.dumps の float 表記と同じ文字列にする
function fmtHundredths(v) {
  let sign = "";
  if (v < 0) { sign = "-"; v = -v; }
  const ip = v / 100 | 0;
  const fp = v % 100;
  if (fp % 10 === 0) return sign + ip + "." + (fp / 10 | 0);
  return sign + ip + "." + PAD2[fp];
}

function daysInMonth(y, mo) {
  if (mo === 2) return y % 4 === 0 && (y % 100 !== 0 || y % 400 === 0) ? 29 : 28;
  return mo === 4 || mo === 6 || mo === 9 || mo === 11 ? 30 : 31;
}

// UTCの年月日時分に+9時間して "YYYY-MM-DD HH:MM" にする。
// 存在しない日時なら null（Date.UTC は繰り上げてしまうので使わない）
function fmtJst(y, mo, d, h, mi) {
  if (y < 1 || mo < 1 || mo > 12 || d < 1 || d > daysInMonth(y, mo) ||
      h > 23 || mi > 59) {
    return null;
  }
  h += 9;
  if (h >= 24) {
    h -= 24;
    if (++d > daysInMonth(y, mo)) {
      d = 1;
      if (++mo > 12) { mo = 1; y++; }
    }
  }
  return String(y).padStart(4, "0") + "-" + PAD2[mo] + "-" + PAD2[d] + " " +
    PAD2[h] + ":" + PAD2[mi];
}

// ビット位置 bp から bits（最大16）ビット読む
function read(data, bp, bits) {
  const i = bp >> 3;
  return (((data[i] << 16) | (data[i + 1] << 8) | data[i + 2]) >>>
    (24 - (bp & 7) - bits)) & ((1 << bits) - 1);
}

// 1パス目: 全メッシュを values / blocks に展開し、counts に震度別件数を入れる。
// 3次メッシュの数を返す。電文が壊れていれば -1
function decode(data, bp, end, wMesh2, wMesh3, wQuarter) {
  const vals = values, blk = blocks, cnt = counts;
  let n = 0;
  let b = 0;
  if (bp + wMesh2 > end) return -1;
  let nMesh2 = read(data, bp, wMesh2);
  bp += wMesh2;
  for (; nMesh2 > 0; nMesh2--) {
    if (bp + 22 + wMesh3 > end) return -1;
    const lat1 = read(data, bp, 7), lon1 = read(data, bp + 7, 7);
    const lat2 = read(data, bp + 14, 4), lon2 = read(data, bp + 18, 4);
    if (lat1 > 99 || lon1 > 99 || lat2 > 9 || lon2 > 9) return -1;
    const head = DIGITS2[lat1] | (DIGITS2[lon1] << 16);
    const mid = DIGITS2[lat2 * 10 + lon2];
    let nMesh3 = read(data, bp + 22, wMesh3);
    bp += 22 + wMesh3;
    for (; nMesh3 > 0; nMesh3--) {
      if (bp + 8 + wQuarter > end) return -1;
      const lat3 = read(data, bp, 4), lon3 = read(data, bp + 4, 4);
      if (lat3 > 9 || lon3 > 9) return -1;
      const nQuarter = read(data, bp + 8, wQuarter);
      bp += 8 + wQuarter;
      if (bp + nQuarter * 13 > end) return -1;
      blk[b] = head;
      blk[b + 1] = mid | (DIGITS2[lat3 * 10 + lon3] << 16);
      blk[b + 2] = nQuarter;
      b += 3;
      for (const stop = n + nQuarter; n < stop; n++) {
        const i = bp >> 3;
        const v = (((data[i] << 16) | (data[i + 1] << 8) | data[i + 2]) >>>
          (11 - (bp & 7))) & 8191;
        bp += 13;
        vals[n] = v;
        cnt[v & 127]++;
      }
    }
  }
  return b / 3;
}

// 2パス目: 各メッシュを震度グループの書き込み位置へ14バイトずつ書く
function writeCodes(view, nBlocks) {
  const vals = values, blk = blocks, at = pos;
  let n = 0;
  for (let b = 0, bEnd = nBlocks * 3; b < bEnd; b += 3) {
    const w0 = blk[b], w1 = blk[b + 1];
    for (const stop = n + blk[b + 2]; n < stop; n++) {
      const v = vals[n];
      const p = at[v & 127];
      at[v & 127] = p + 14;
      view.setInt32(p, w0, true);
      view.setInt32(p + 4, w1, true);
      view.setInt32(p + 8, SUFFIX[v >> 7], true);
      view.setInt16(p + 12, 0x2220, true); // ' "'
    }
  }
}

export function parseData(data) {
  const len = data.length;
  if (len < 32 ||
      data[0] !== 0x42 || data[1] !== 0x55 || data[2] !== 0x46 ||
      data[3] !== 0x52 ||
      data[len - 4] !== 0x37 || data[len - 3] !== 0x37 ||
      data[len - 2] !== 0x37 || data[len - 1] !== 0x37) {
    return ERROR;
  }
  // 第0節の全長と合わなければ、欠落や重複がある
  if (((data[4] << 16) | (data[5] << 8) | data[6]) !== len) return ERROR;

  // 第1節（発表時刻は17オクテット目まで）
  const section1Octet = (data[8] << 16) | (data[9] << 8) | data[10];
  if (section1Octet < 17) return ERROR;
  const center = data[13] === 34 ? "気象庁" : "不明";
  const issueTime = fmtJst(2000 + data[20], data[21], data[22],
    data[23], data[24]);
  if (issueTime === null) return ERROR;

  // 第3節: 反復回数のビット幅と津波時補助表現の有無だけ取る
  const s3 = 8 + section1Octet;
  const section3Octet = (data[s3] << 16) | (data[s3 + 1] << 8) | data[s3 + 2];
  const s4 = s3 + section3Octet;
  if (s4 + 8 > len) return ERROR;
  const widths = [];
  let hasAux = false;
  for (let i = s3 + 7; i < s4 - 1; i += 2) {
    const v = (data[i] << 8) | data[i + 1];
    if ((v & 0xc0ff) === 0x4000) {
      // 次の記述子が反復回数: (0,31,1)=8bit, (0,31,2)=16bit, (0,31,3)=8bit
      const nv = i + 3 < s4 ? (data[i + 2] << 8) | data[i + 3] : 0;
      if (nv < 0x1f01 || nv > 0x1f03) return ERROR; // 幅が分からない
      widths.push(nv === 0x1f02 ? 16 : 8);
    } else if (v === 0x08c2) { // (0,8,194)
      hasAux = true;
    }
  }
  if (widths.length < 4) return ERROR;

  // 第4節。end は末尾の "7777" の直前
  const end = (len - 4) * 8;
  let bp = (s4 + 4) * 8;
  // 階級震度テーブル（1件27ビット）は出力しないので読み飛ばす
  bp += widths[0] + read(data, bp, widths[0]) * 27;
  // 訓練フラグ〜マグニチュードは固定長（102ビット、津波時は+46ビット）
  if (bp + (hasAux ? 148 : 102) > end) return ERROR;

  const isTraining = read(data, bp, 7) === 1 ? "true" : "false";
  const originTime = fmtJst(read(data, bp + 7, 12), read(data, bp + 19, 4),
    read(data, bp + 23, 6), read(data, bp + 29, 5), read(data, bp + 34, 6));
  if (originTime === null) return ERROR;
  const code = read(data, bp + 40, 10);
  bp += 50;
  let auxS = "";
  if (hasAux) {
    // 先頭7ビット（現象の位置の修飾）は使わない
    const point = read(data, bp + 7, 10);
    const azimuth = read(data, bp + 17, 16);
    const distance = read(data, bp + 33, 13);
    bp += 46;
    auxS = ', "auxiliary": {"pointCode": ' +
      (point === 1023 ? "null" : point) +
      ', "azimuth": ' +
      (azimuth === 65535 ? "null" : fmtHundredths(azimuth)) +
      ', "distance": ' +
      (distance === 8191 ? "null" : distance) + "}";
  }
  const lat = read(data, bp, 15);
  const lon = read(data, bp + 15, 16);
  const depth = read(data, bp + 31, 14);
  const mag = read(data, bp + 45, 7);
  bp += 52;

  // 入力長から決まる上限まで作業領域を確保する
  // （4分の1メッシュは13ビット、3次メッシュは最短16ビット）
  const maxValues = (len * 8 / 13 | 0) + 1;
  if (values.length < maxValues) {
    values = new Uint16Array(maxValues);
    blocks = new Int32Array(((len >> 1) + 1) * 3);
  }
  counts.fill(0);
  const nBlocks = decode(data, bp, end, widths[1], widths[2], widths[3]);
  if (nBlocks < 0) return ERROR;

  const header = '{"issue": {"creationCenter": "' + center +
    '", "dateTime": "' + issueTime +
    '", "isTraining": ' + isTraining +
    '}, "earthquake": {"originTime": "' + originTime +
    '", "hypocenter": {"code": ' + (code === 1023 ? "null" : code) +
    ', "latitude": ' + (lat === 32767 ? "null" : fmtHundredths(lat - 9000)) +
    ', "longitude": ' + (lon === 65535 ? "null" : fmtHundredths(lon - 18000)) +
    ', "depth": ' + (depth === 16383 ? "null" : depth) + "}" +
    auxS +
    ', "magnitude": ' +
    (mag === 0 ? "null" : mag === 127 ? '"8+"' : INTENSITY[mag]) +
    '}, "meshes": [';

  // ヘッダーは1KB未満、グループの定型部分は1つ64バイト未満
  let total = 0;
  for (let i = 0; i < 128; i++) total += counts[i];
  const capacity = 1024 + 128 * 64 + total * 14;
  if (out.length < capacity) {
    out = Buffer.allocUnsafeSlow(capacity);
    outView = new DataView(out.buffer, out.byteOffset, out.byteLength);
  }

  // グループの先頭部分を書き、コードの書き込み位置を確定する
  let p = out.write(header, 0, "utf8");
  for (let i = 0; i < 128; i++) {
    const raw = ORDER[i];
    const n = counts[raw];
    if (n === 0) continue;
    p += out.write('{"intensity": ' + INTENSITY[raw] + ', "codes": ["', p, "latin1");
    pos[raw] = p;
    p += n * 14 + 1; // 最後の '", "'（4バイト）は '"]}, '（5バイト）になる
  }
  writeCodes(outView, nBlocks);
  // 各グループの末尾を閉じる（pos はグループの終端まで進んでいる）
  for (let raw = 0; raw < 128; raw++) {
    if (counts[raw] !== 0) out.write('"]}, ', pos[raw] - 4, "latin1");
  }
  if (total !== 0) p -= 2; // 最後のグループの ', ' を上書きする
  p += out.write("]}", p, "latin1");
  return out.utf8Slice(0, p);
}
