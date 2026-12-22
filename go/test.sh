#!/bin/sh
# IXAC41 go版テスト。
# 使い方:
#   1. テスト用 .bin をこのフォルダ（test.sh と同じフォルダ）に置く
#   2. sh test.sh [--json | --geojson]
#      --json    純粋版 ixac41.go をテストする（デフォルト）
#      --geojson GeoJSON版 ixac41_geojson.go をテストする
#
# IXAC41は1電文512KB以下になるようオクテット単位で分割して配信される。
# 同じフォルダに .bin が複数ある場合は、分割電文の断片とみなして
# ファイル名順（辞書順）にバイト連結し、1つのBUFRとして扱う。
# ファイル名が分割順（番号順）になるよう名前を付けること。
#
# 結合の妥当性チェック:
#   - 先頭ファイルが "BUFR" で始まること
#   - 連結結果が "7777" で終わること
#   - 連結結果の長さがBUFR全長フィールド（バイト4-6）と一致すること
#   - 個々のファイルが単体で完結したBUFRの場合は、複数あっても
#     結合する意味がないのでエラー
# .bin が1つだけの場合は、完結したBUFRなら通常通りテストし、
# 完結していない（分割の一部だけ）ならエラー。
#
# 速度測定は選択した変換を warmup 3回のあと100回実行して集計する
# （結合・ファイル読み込みは計測に含めない）。計測が全部終わったあと、
# 変換結果を同じフォルダへ出力する（--json なら result.json、
# --geojson なら result.geojson。末尾改行なしで、ファイルの
# SHA-256が表示値と一致する。書き込みは計測に含めない）。
set -eu
cd "$(dirname "$0")"

mode="json"
case "${1:-}" in
  ""|--json) mode="json" ;;
  --geojson) mode="geojson" ;;
  *)
    echo "使い方: sh test.sh [--json | --geojson]（デフォルトは --json）" >&2
    exit 1
    ;;
esac
if [ $# -gt 1 ]; then
  echo "使い方: sh test.sh [--json | --geojson]（デフォルトは --json）" >&2
  exit 1
fi

if ! command -v go >/dev/null 2>&1; then
  echo "エラー: Goコンパイラ（go）が見つかりません。Go公式サイト（https://go.dev/dl/）からインストールしてPATHを通してください。" >&2
  exit 1
fi
# 選択した方だけをビルドする（GeoJSON版は //go:build ignore 付きのため
# ファイル名を指定してビルドする）
if [ "$mode" = "geojson" ]; then
  go build -o ixac41_go_geojson ixac41_geojson.go
  bin="./ixac41_go_geojson"
  out_name="result.geojson"
else
  go build -o ixac41_go ixac41.go
  bin="./ixac41_go"
  out_name="result.json"
fi

# .bin 一覧（ファイル名順）。スペースを含むファイル名には未対応
bins=""
count=0
for f in ./*.bin; do
  [ -e "$f" ] || continue
  bins="$bins $f"
  count=$((count + 1))
done
if [ "$count" -eq 0 ]; then
  echo "テスト用 .bin がありません。同じフォルダに .bin を置いてから実行してください。"
  exit 1
fi

head4() { head -c 4 "$1"; }
tail4() { tail -c 4 "$1"; }

if [ "$count" -gt 1 ]; then
  for f in $bins; do
    if [ "$(head4 "$f")" = "BUFR" ] && [ "$(tail4 "$f")" = "7777" ]; then
      echo "エラー: 完結済みの .bin が含まれているため結合できません: ${f#./}（分割電文の断片だけを置いてください）"
      exit 1
    fi
  done
fi

# 先頭ファイルの確認
set -- $bins
first="$1"
if [ "$(head4 "$first")" != "BUFR" ]; then
  echo "エラー: 先頭ファイルが BUFR で始まっていません: ${first#./}（ファイル名順が分割順になっているか確認してください）"
  exit 1
fi

combined=".combined.tmp"
result_tmp=".result.tmp"
trap 'rm -f "$combined" "$result_tmp"' EXIT
cat $bins > "$combined"

if [ "$(tail4 "$combined")" != "7777" ]; then
  echo "エラー: 結合結果が 7777 で終わっていません（分割電文が不足している可能性があります）"
  exit 1
fi

size=$(wc -c < "$combined" | tr -d ' ')
set -- $(od -An -tu1 -j 4 -N 3 "$combined")
total=$(( $1 * 65536 + $2 * 256 + $3 ))
if [ "$size" -ne "$total" ]; then
  echo "エラー: 結合結果の長さ ($size bytes) がBUFR全長フィールド ($total bytes) と一致しません"
  exit 1
fi

label=""
for f in $bins; do
  if [ -z "$label" ]; then label="${f#./}"; else label="$label + ${f#./}"; fi
done

# 純粋版CLIは末尾改行付き、GeoJSON版CLIは改行なしで出力する。
# 結果ファイルはどちらも末尾改行なしにそろえる。
if [ "$mode" = "geojson" ]; then
  "$bin" "$combined" > "$result_tmp"
else
  "$bin" "$combined" | head -c -1 > "$result_tmp"
fi
bytes=$(wc -c < "$result_tmp" | tr -d ' ')
hash=$(sha256sum "$result_tmp" | cut -c1-16)
echo "ok: $label ($mode $bytes bytes, sha256 $hash...)"
bench_out=$("$bin" --bench "$combined" 100)
# 他言語と同じ形式にするため、集計行末尾の "(100 runs)" にファイル名を足す
printf '%s\n' "$bench_out" | while IFS= read -r line; do
  echo "${line% (100 runs)} (100 runs, $label)"
done
mv "$result_tmp" "$out_name"
echo "$out_name に出力しました。"
