// IXAC41 Node.js / Bun版テスト。
//
// 使い方:
//   1. テスト用 .bin をこのフォルダ（test.mjs と同じフォルダ）に置く
//   2. node test.mjs [--json | --geojson]（bunフォルダでは bun test.mjs）
//      --json    純粋版 ixac41.mjs の parseData をテストする（デフォルト）
//      --geojson GeoJSON版 ixac41_geojson.mjs の parseGeoJson をテストする
//
// IXAC41は1電文512KB以下になるようオクテット単位で分割して配信される。
// 同じフォルダに .bin が複数ある場合は、分割電文の断片とみなして
// ファイル名順（辞書順）にバイト連結し、1つのBUFRとして扱う。
// ファイル名が分割順（番号順）になるよう名前を付けること。
//
// 結合の妥当性チェック:
//   - 先頭ファイルが "BUFR" で始まること
//   - 連結結果が "7777" で終わること
//   - 連結結果の長さがBUFR全長フィールド（バイト4-6）と一致すること
//   - 個々のファイルが単体で完結したBUFRの場合は、複数あっても
//     結合する意味がないのでエラー
// .bin が1つだけの場合は、完結したBUFRなら通常通りテストし、
// 完結していない（分割の一部だけ）ならエラー。
//
// 速度測定は選択した変換を warmup 3回のあと100回実行して集計する
// （結合・ファイル読み込みは計測に含めない）。計測が全部終わったあと、
// 変換結果を同じフォルダへ出力する（--json なら result.json、
// --geojson なら result.geojson。末尾改行なしで、ファイルの
// SHA-256が表示値と一致する。書き込みは計測に含めない）。
import { readFileSync, readdirSync, writeFileSync } from "node:fs";
import { createHash } from "node:crypto";
import { fileURLToPath } from "node:url";
import { dirname, join } from "node:path";

const label = typeof Bun !== "undefined" ? "bun" : "nodejs";
const HERE = dirname(fileURLToPath(import.meta.url));

const args = process.argv.slice(2);
let mode;
if (args.length === 0 || (args.length === 1 && args[0] === "--json")) {
  mode = "json";
} else if (args.length === 1 && args[0] === "--geojson") {
  mode = "geojson";
} else {
  console.log(`使い方: ${label === "bun" ? "bun" : "node"} test.mjs [--json | --geojson]（デフォルトは --json）`);
  process.exit(1);
}

// 選択した方だけを読み込む（純粋版だけでも --json が動くように）
const parse = mode === "geojson"
  ? (await import("./ixac41_geojson.mjs")).parseGeoJson
  : (await import("./ixac41.mjs")).parseData;

const bins = readdirSync(HERE).filter((f) => f.endsWith(".bin")).sort();

if (bins.length === 0) {
  console.log("テスト用 .bin がありません。同じフォルダに .bin を置いてから実行してください。");
  process.exit(1);
}

function fail(msg) {
  console.log(msg);
  process.exit(1);
}

const parts = bins.map((name) => [name, readFileSync(join(HERE, name))]);
const isBufr = (d) => d.length >= 4 && d.toString("latin1", 0, 4) === "BUFR";
const isEnd = (d) => d.length >= 4 && d.toString("latin1", d.length - 4) === "7777";

if (parts.length > 1) {
  for (const [name, data] of parts) {
    if (isBufr(data) && isEnd(data)) {
      fail(`エラー: 完結済みの .bin が含まれているため結合できません: ${name}（分割電文の断片だけを置いてください）`);
    }
  }
}
if (!isBufr(parts[0][1])) {
  fail(`エラー: 先頭ファイルが BUFR で始まっていません: ${parts[0][0]}（ファイル名順が分割順になっているか確認してください）`);
}
const data = Buffer.concat(parts.map(([, d]) => d));
if (!isEnd(data)) {
  fail("エラー: 結合結果が 7777 で終わっていません（分割電文が不足している可能性があります）");
}
const total = (data[4] << 16) | (data[5] << 8) | data[6];
if (data.length !== total) {
  fail(`エラー: 結合結果の長さ (${data.length} bytes) がBUFR全長フィールド (${total} bytes) と一致しません`);
}

const names = bins.join(" + ");
const result = parse(data);
const hash = createHash("sha256").update(result).digest("hex");
console.log(
  `ok: ${names} (${mode} ${Buffer.byteLength(result)} bytes, ` +
  `sha256 ${hash.slice(0, 16)}...)`);

function bench(kind, fn) {
  for (let i = 0; i < 3; i++) fn(data); // warmup (100回には含めない)
  const times = [];
  for (let i = 0; i < 100; i++) {
    const t0 = performance.now();
    fn(data);
    times.push((performance.now() - t0) / 1000);
  }
  times.sort((a, b) => a - b);
  const median = (times[49] + times[50]) / 2;
  const avg = times.reduce((s, t) => s + t, 0) / times.length;
  console.log(
    `${label} ${kind}: median=${median.toFixed(4)}s ` +
    `min=${times[0].toFixed(4)}s avg=${avg.toFixed(4)}s (100 runs, ${names})`);
}

bench(mode, parse);

// 計測が全部終わってから結果を出力する（計測には含めない）
const outName = mode === "geojson" ? "result.geojson" : "result.json";
writeFileSync(join(HERE, outName), result);
console.log(`${outName}に出力しました。`);
