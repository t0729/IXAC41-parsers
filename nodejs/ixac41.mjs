// IXAC41（推計震度分布図BUFR）専用パーサー Node.js / Bun 共通最適化版。
//
// parseData(data: Uint8Array) -> string  JSON文字列を返す。
// BUFRバイト列を直接読み、中間表現を経由しない。
// GeoJSON変換は含まない（GeoJSON版は ixac41_geojson.mjs）。
// 出力は Python 版（ixac41.py）と文字列まで完全一致する
// （json.dumps の既定セパレータ ", " / ": " 形式を手動組み立てで再現。
//   JSON.stringify は区切り文字が違うため使わない）。
//
// 最適化ポイント:
// - 記述子列の再帰解釈をやめ、IXAC41固定構造で直接読む
//   （反復回数のビット幅と津波時補助表現の有無だけ第3節から取る）
// - intensityTable は出力しないのでビットを読み飛ばす
// - ビット読みは32bitアキュムレータ（V8/JSCのSMI範囲に収まる）。
//   4分の1メッシュは13ビットをまとめて読み、最内ループは
//   関数呼び出しなしでアキュムレータを直接触る
// - メッシュコードは接頭辞（8桁）＋事前生成した末尾2桁64種の連結。
//   同一3次メッシュ内では64種を配列キャッシュして使い回す
// - meshes のグループ化は震度の生値を添字にした配列128本
//   （Map＋ソート不要で震度の高い順・欠測最後に並ぶ）
// - JSONは文字列配列に溜めて最後に join（codes は '", "' で一括 join）
//
// 時刻はBUFR内UTCなので+9時間してJSTで出す（気象庁仕様No.40102）。
// マグニチュード127は "8+"、0は null。エラー時は {"status": "error"}。

const SUFFIX = [];
for (let h = 0; h < 8; h++)
  for (let q = 0; q < 8; q++) SUFFIX.push("" + h + q);
// 震度の生値 -> JSON表記（0.1単位、127=欠測は使わない）
const INTENSITY = [];
for (let i = 0; i < 127; i++) INTENSITY.push((i / 10 | 0) + "." + (i % 10));
const PAD2 = [];
for (let i = 0; i < 100; i++) PAD2.push(i < 10 ? "0" + i : "" + i);

// 0.01単位の整数を Python json.dumps の float 表記と同じ文字列にする
function fmtHundredths(v) {
  let sign = "";
  if (v < 0) { sign = "-"; v = -v; }
  const ip = v / 100 | 0;
  const fp = v % 100;
  if (fp === 0) return sign + ip + ".0";
  if (fp % 10 === 0) return sign + ip + "." + (fp / 10 | 0);
  return sign + ip + "." + PAD2[fp];
}

// UTCの年月日時分に+9時間して "YYYY-MM-DD HH:MM" にする
function fmtJst(y, mo, d, h, mi) {
  const dt = new Date(Date.UTC(y, mo - 1, d, h + 9, mi));
  return dt.getUTCFullYear() + "-" + PAD2[dt.getUTCMonth() + 1] + "-" +
    PAD2[dt.getUTCDate()] + " " + PAD2[dt.getUTCHours()] + ":" +
    PAD2[dt.getUTCMinutes()];
}

export function parseData(data) {
  const len = data.length;
  if (len < 8 ||
      data[0] !== 0x42 || data[1] !== 0x55 || data[2] !== 0x46 ||
      data[3] !== 0x52 ||
      data[len - 4] !== 0x37 || data[len - 3] !== 0x37 ||
      data[len - 2] !== 0x37 || data[len - 1] !== 0x37) {
    return '{"status": "error"}';
  }

  // 第1節
  const section1Octet = (data[8] << 16) | (data[9] << 8) | data[10];
  const center = data[13] === 34 ? "気象庁" : "不明";
  const issueTime = fmtJst(2000 + data[20], data[21], data[22],
    data[23], data[24]);

  // 第3節: 反復回数のビット幅と津波時補助表現の有無だけ取る
  const s3 = 8 + section1Octet;
  const section3Octet = (data[s3] << 16) | (data[s3 + 1] << 8) | data[s3 + 2];
  const widths = [];
  let hasAux = false;
  for (let i = s3 + 7; i < s3 + section3Octet - 1; i += 2) {
    const v = (data[i] << 8) | data[i + 1];
    const f = v >> 14, x = (v >> 8) & 0x3f, y = v & 0xff;
    if (f === 1 && y === 0) {
      // 次の記述子が反復回数: (0,31,1)=8bit, (0,31,2)=16bit, (0,31,3)=8bit
      const nv = (data[i + 2] << 8) | data[i + 3];
      widths.push((nv & 0xff) === 2 ? 16 : 8);
    } else if (f === 0 && x === 8 && y === 194) {
      hasAux = true;
    }
  }
  const wTable = widths[0], wMesh2 = widths[1],
    wMesh3 = widths[2], wQuarter = widths[3];

  // 第4節
  const s4 = s3 + section3Octet;
  let idx = s4 + 4;
  let acc = 0;
  let accbits = 0;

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

  // 階級震度テーブル（1件27ビット）は出力しないので読み飛ばす
  {
    let bits = read(wTable) * 27;
    if (bits <= accbits) {
      accbits -= bits;
      acc &= (1 << accbits) - 1;
    } else {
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
  }

  const isTraining = read(7) === 1 ? "true" : "false";
  const originTime = fmtJst(read(12), read(4), read(6), read(5), read(6));

  const code = read(10);
  const codeS = code === 1023 ? "null" : "" + code;
  let auxS = "";
  if (hasAux) {
    read(7); // 現象の位置の修飾
    const point = read(10);
    const azimuth = read(16);
    const distance = read(13);
    auxS = ', "auxiliary": {"pointCode": ' +
      (point === 1023 ? "null" : point) +
      ', "azimuth": ' +
      (azimuth === 65535 ? "null" : fmtHundredths(azimuth)) +
      ', "distance": ' +
      (distance === 8191 ? "null" : distance) + "}";
  }
  const lat = read(15);
  const latS = lat === 32767 ? "null" : fmtHundredths(lat - 9000);
  const lon = read(16);
  const lonS = lon === 65535 ? "null" : fmtHundredths(lon - 18000);
  const depth = read(14);
  const depthS = depth === 16383 ? "null" : "" + depth;
  const mag = read(7);
  const magS = mag === 0 ? "null" : mag === 127 ? '"8+"' : INTENSITY[mag];

  const groups = new Array(128);
  for (let i = 0; i < 128; i++) groups[i] = [];

  const nMesh2 = read(wMesh2);
  for (let a = 0; a < nMesh2; a++) {
    const codeHead = PAD2[read(7)] + PAD2[read(7)] + read(4) + read(4);
    const nMesh3 = read(wMesh3);
    for (let b = 0; b < nMesh3; b++) {
      const code3 = codeHead + read(4) + read(4);
      const cache = new Array(64);
      const nQuarter = read(wQuarter);
      for (let c = 0; c < nQuarter; c++) {
        while (accbits < 13) {
          acc = (acc << 8) | data[idx++];
          accbits += 8;
        }
        accbits -= 13;
        const v = (acc >>> accbits) & 8191;
        acc &= (1 << accbits) - 1;
        const key = v >> 7;
        let codeStr = cache[key];
        if (codeStr === undefined) {
          codeStr = code3 + SUFFIX[key];
          cache[key] = codeStr;
        }
        groups[v & 127].push(codeStr);
      }
    }
  }

  const parts = [
    '{"issue": {"creationCenter": "', center,
    '", "dateTime": "', issueTime,
    '", "isTraining": ', isTraining,
    '}, "earthquake": {"originTime": "', originTime,
    '", "hypocenter": {"code": ', codeS,
    ', "latitude": ', latS,
    ', "longitude": ', lonS,
    ', "depth": ', depthS, "}",
    auxS,
    ', "magnitude": ', magS,
    '}, "meshes": [',
  ];
  let first = true;
  for (let raw = 126; raw >= 0; raw--) {
    const codes = groups[raw];
    if (codes.length) {
      if (first) first = false; else parts.push(", ");
      parts.push('{"intensity": ', INTENSITY[raw],
        ', "codes": ["', codes.join('", "'), '"]}');
    }
  }
  if (groups[127].length) {
    if (!first) parts.push(", ");
    parts.push('{"intensity": null, "codes": ["',
      groups[127].join('", "'), '"]}');
  }
  parts.push("]}");
  return parts.join("");
}
