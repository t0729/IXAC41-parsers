// IXAC41（推計震度分布図BUFR）GeoJSON変換 Node.js / Bun 共通最適化版。
//
// parseGeoJson(data: Uint8Array) -> string  GeoJSON文字列を返す
// （震度ごとにMultiPolygonへ集約、欠測nullは除外、座標は小数6桁固定）。
// BUFRバイト列を直接読み、中間表現を経由しない。
// JSON変換は含まない（純粋版は ixac41.mjs）。単体で動作する。
// 出力は Python 版（ixac41_geojson.py）と文字列まで完全一致する。
//
// 最適化ポイント:
// - 記述子列の再帰解釈をやめ、IXAC41固定構造で直接読む
//   （反復回数のビット幅と津波時補助表現の有無だけ第3節から取る）
// - intensityTable と訓練フラグ〜マグニチュードは出力しないので
//   ビットを読み飛ばす
// - ビット読みは32bitアキュムレータ（V8/JSCのSMI範囲に収まる）。
//   4分の1メッシュは13ビットをまとめて読み、最内ループは
//   関数呼び出しなしでアキュムレータを直接触る
// - メッシュコード文字列は作らず、1次〜4分の1の番号から格子番号を
//   整数演算で直接求める。座標はマイクロ度の整数から小数6桁固定で書き、
//   浮動小数点を使わない
// - ポリゴンは座標文字列そのものではなく、区切り文字込みの
//   「チャンク」10個の並びとして組み立てる:
//     ,[[[経度, 緯度],[ 経度2, 緯度],[ 経度2, 緯度2],[ 経度, 緯度2],
//     [ 経度, 緯度]]]
//   チャンクは格子番号ごとに有限種類（最大41305種）しかないので、
//   モジュール読み込み時に全種類を事前計算してテーブル化する
//   （純粋版 ixac41.mjs の読み込みには影響しない）。
//   震度グループごとにチャンクの参照を配列へ溜めるが、配列が
//   巨大になると join とGCが重くなるため、256ポリゴンごとに
//   join して文字列化し、グループ側にはその文字列を溜める。
//   先頭ポリゴンの余分なカンマは最後に1文字落とす
// - グループ化は震度の生値を添字にした配列127本
//   （Map＋ソート不要で震度の高い順に並ぶ。欠測127は除外）
//
// エラー時は {"status": "error"}。電文の長さが第0節の全長と違う場合、
// 読み取りが電文の末尾を越える場合、メッシュ番号が範囲外の場合もエラーにする。

const ERROR = '{"status": "error"}';

// 震度の生値 -> JSON表記（0.1単位、127=欠測は使わない）
const INTENSITY = [];
for (let i = 0; i < 127; i++) INTENSITY.push((i / 10 | 0) + "." + (i % 10));

// (half<<3)|quarter -> 3次メッシュ内の格子オフセット。
// half・quarter は 1=南西, 2=南東, 3=北西, 4=北東。
// 緯度は7.5秒単位（=1/480度）、経度は11.25秒単位（=1/320度）の
// 格子番号で扱う（標準地域メッシュ / JIS X 0410）。
const DLAT = new Array(64).fill(0);
const DLON = new Array(64).fill(0);
for (let h = 1; h <= 4; h++) {
  for (let q = 1; q <= 4; q++) {
    DLAT[(h << 3) | q] = ((h - 1) >> 1) * 2 + ((q - 1) >> 1);
    DLON[(h << 3) | q] = ((h - 1) & 1) * 2 + ((q - 1) & 1);
  }
}

// マイクロ度（度×10^6の整数）を小数6桁固定の文字列にする
function fmtMicro(micro) {
  const ip = micro / 1000000 | 0;
  const fp = micro % 1000000;
  return ip + "." + String(fp).padStart(6, "0");
}

// チャンクの事前計算テーブル。格子番号は
// 1次(7bit)*320 + 2次(4bit)*40 + 3次(4bit)*4 + オフセット(0..3)
// で最大41303、+1した側も含めて41305種しかない。
// LON_A[u] = ",[[[<経度u>,"  LON_C[u] = "<経度u>,"
// LAT_B[u] = "<緯度u>],["    LAT_D[u] = "<緯度u>]]]"
const LON_A = [];
const LON_C = [];
const LAT_B = [];
const LAT_D = [];
for (let u = 0; u < 41305; u++) {
  const lonS = fmtMicro(100000000 + u * 3125);
  LON_A.push(",[[[" + lonS + ",");
  LON_C.push(lonS + ",");
  const latS = fmtMicro(Math.floor((u * 1000000 + 240) / 480));
  LAT_B.push(latS + "],[");
  LAT_D.push(latS + "]]]");
}

// チャンク配列を join してグループへ移すポリゴン数の単位
const BATCH = 256;

export function parseGeoJson(data) {
  const len = data.length;
  if (len < 8 ||
      data[0] !== 0x42 || data[1] !== 0x55 || data[2] !== 0x46 ||
      data[3] !== 0x52 ||
      data[len - 4] !== 0x37 || data[len - 3] !== 0x37 ||
      data[len - 2] !== 0x37 || data[len - 1] !== 0x37) {
    return ERROR;
  }
  // 第0節の全長と合わなければ、欠落や重複がある
  if (((data[4] << 16) | (data[5] << 8) | data[6]) !== len) return ERROR;

  const section1Octet = (data[8] << 16) | (data[9] << 8) | data[10];
  const s3 = 8 + section1Octet;
  const section3Octet = (data[s3] << 16) | (data[s3 + 1] << 8) | data[s3 + 2];
  const s4 = s3 + section3Octet;
  if (s4 + 8 > len) return ERROR;
  const widths = [];
  let hasAux = false;
  for (let i = s3 + 7; i < s4 - 1; i += 2) {
    const v = (data[i] << 8) | data[i + 1];
    const f = v >> 14, x = (v >> 8) & 0x3f, y = v & 0xff;
    if (f === 1 && y === 0) {
      // 次の記述子が反復回数: (0,31,1)=8bit, (0,31,2)=16bit, (0,31,3)=8bit
      const nv = i + 3 < s4 ? (data[i + 2] << 8) | data[i + 3] : 0;
      if (nv < 0x1f01 || nv > 0x1f03) return ERROR; // 幅が分からない
      widths.push(nv === 0x1f02 ? 16 : 8);
    } else if (f === 0 && x === 8 && y === 194) {
      hasAux = true;
    }
  }
  if (widths.length < 4) return ERROR;
  const wTable = widths[0], wMesh2 = widths[1],
    wMesh3 = widths[2], wQuarter = widths[3];

  const end = (len - 4) * 8; // 末尾の "7777" の直前のビット位置
  let idx = s4 + 4;
  let acc = 0;
  let accbits = 0;

  // 残りが bits ビット以上あるか。範囲外は undefined（=0）として
  // 読めてしまうので、read / skip の前に必ず確認する
  function has(bits) {
    return idx * 8 - accbits + bits <= end;
  }

  function read(bits) {
    while (accbits < bits) {
      acc = (acc << 8) | data[idx++];
      accbits += 8;
    }
    accbits -= bits;
    const value = (acc >>> accbits) & ((1 << bits) - 1);
    acc &= (1 << accbits) - 1;
    return value;
  }

  function skip(bits) {
    if (bits <= accbits) {
      accbits -= bits;
      acc &= (1 << accbits) - 1;
      return;
    }
    bits -= accbits;
    acc = 0;
    accbits = 0;
    idx += bits >> 3;
    bits &= 7;
    if (bits) {
      acc = data[idx++] & ((1 << (8 - bits)) - 1);
      accbits = 8 - bits;
    }
  }

  if (!has(wTable)) return ERROR;
  const tableBits = read(wTable) * 27;
  if (!has(tableBits)) return ERROR;
  skip(tableBits);
  // 訓練フラグ〜マグニチュードはGeoJSONに出さないので読み飛ばす
  // 7+12+4+6+5+6（訓練・発生時刻）+10（震央コード）
  // +[7+10+16+13（津波時補助表現）]+15+16+14+7（緯度・経度・深さ・M）
  const fixedBits = 7 + 12 + 4 + 6 + 5 + 6 + 10 +
    (hasAux ? 7 + 10 + 16 + 13 : 0) + 15 + 16 + 14 + 7;
  if (!has(fixedBits + wMesh2)) return ERROR;
  skip(fixedBits);

  const groups = new Array(127); // 欠測127は除外
  const pend = new Array(127);
  for (let i = 0; i < 127; i++) {
    groups[i] = [];
    pend[i] = [];
  }
  const cnt = new Int32Array(127);

  const nMesh2 = read(wMesh2);
  for (let a = 0; a < nMesh2; a++) {
    if (!has(22 + wMesh3)) return ERROR;
    const p1Lat = read(7), p1Lon = read(7);
    const p2Lat = read(4), p2Lon = read(4);
    if (p1Lat > 99 || p1Lon > 99 || p2Lat > 9 || p2Lon > 9) return ERROR;
    const latBase = p1Lat * 320 + p2Lat * 40;
    const lonBase = p1Lon * 320 + p2Lon * 40;
    const nMesh3 = read(wMesh3);
    for (let b = 0; b < nMesh3; b++) {
      if (!has(8 + wQuarter)) return ERROR;
      const p3Lat = read(4), p3Lon = read(4);
      const nQuarter = read(wQuarter);
      if (p3Lat > 9 || p3Lon > 9 || !has(nQuarter * 13)) return ERROR;
      const lat3 = latBase + p3Lat * 4;
      const lon3 = lonBase + p3Lon * 4;
      for (let c = 0; c < nQuarter; c++) {
        while (accbits < 13) {
          acc = (acc << 8) | data[idx++];
          accbits += 8;
        }
        accbits -= 13;
        const v = (acc >>> accbits) & 8191;
        acc &= (1 << accbits) - 1;
        const raw = v & 127;
        if (raw === 127) continue;
        const key = v >> 7;
        const latU = lat3 + DLAT[key];
        const lonU = lon3 + DLON[key];
        const ca = LON_A[lonU];
        const cc = LON_C[lonU];
        const cc2 = LON_C[lonU + 1];
        const cb = LAT_B[latU];
        const cb2 = LAT_B[latU + 1];
        const cd = LAT_D[latU];
        // ポリゴン1件 = チャンク10個（先頭カンマ込み）
        pend[raw].push(ca, cb, cc2, cb, cc2, cb2, cc, cb2, cc, cd);
        if (++cnt[raw] >= BATCH) {
          groups[raw].push(pend[raw].join(""));
          pend[raw].length = 0;
          cnt[raw] = 0;
        }
      }
    }
  }
  for (let r = 0; r < 127; r++) {
    if (pend[r].length) groups[r].push(pend[r].join(""));
  }

  const parts = ['{"type":"FeatureCollection","features":['];
  let first = true;
  for (let raw = 126; raw >= 0; raw--) {
    const polys = groups[raw];
    if (polys.length) {
      if (first) first = false; else parts.push(",");
      parts.push(
        '{"type":"Feature","properties":{"intensity":', INTENSITY[raw],
        '},"geometry":{"type":"MultiPolygon","coordinates":[',
        // 先頭ポリゴンのカンマを落とす
        polys.join("").slice(1), "]}}");
    }
  }
  parts.push("]}");
  return parts.join("");
}
