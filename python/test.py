"""IXAC41 Python版テスト。

使い方:
  1. テスト用 .bin をこのフォルダ（test.py と同じフォルダ）に置く
  2. python3 test.py [--json | --geojson]
     --json    純粋版 ixac41.py の parse_data をテストする（デフォルト）
     --geojson GeoJSON版 ixac41_geojson.py の parse_geojson をテストする

IXAC41は1電文512KB以下になるようオクテット単位で分割して配信される。
同じフォルダに .bin が複数ある場合は、分割電文の断片とみなして
ファイル名順（辞書順）にバイト連結し、1つのBUFRとして扱う。
ファイル名が分割順（番号順）になるよう名前を付けること。

結合の妥当性チェック:
  - 先頭ファイルが "BUFR" で始まること
  - 連結結果が "7777" で終わること
  - 連結結果の長さがBUFR全長フィールド（バイト4-6）と一致すること
  - 個々のファイルが単体で完結したBUFRの場合は、複数あっても
    結合する意味がないのでエラー
.bin が1つだけの場合は、完結したBUFRなら通常通りテストし、
完結していない（分割の一部だけ）ならエラー。

速度測定は選択した変換を warmup 3回のあと100回実行して集計する
（結合・ファイル読み込みは計測に含めない）。計測が全部終わったあと、
変換結果を同じフォルダへ出力する（--json なら result.json、
--geojson なら result.geojson。末尾改行なしで、ファイルの
SHA-256が表示値と一致する。書き込みは計測に含めない）。
"""
import hashlib
import statistics
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load_bufr(bins):
    """bins（Pathのリスト、ファイル名順）を検証して連結したbytesを返す。
    問題があればエラーメッセージを表示して終了する。"""
    parts = [(p.name, p.read_bytes()) for p in bins]

    if len(parts) > 1:
        for name, data in parts:
            if data[:4] == b"BUFR" and data[-4:] == b"7777":
                print(f"エラー: 完結済みの .bin が含まれているため結合できません: {name}"
                      "（分割電文の断片だけを置いてください）")
                sys.exit(1)

    if parts[0][1][:4] != b"BUFR":
        print(f"エラー: 先頭ファイルが BUFR で始まっていません: {parts[0][0]}"
              "（ファイル名順が分割順になっているか確認してください）")
        sys.exit(1)

    data = b"".join(d for _, d in parts)

    if data[-4:] != b"7777":
        print("エラー: 結合結果が 7777 で終わっていません"
              "（分割電文が不足している可能性があります）")
        sys.exit(1)

    total = int.from_bytes(data[4:7], "big")
    if len(data) != total:
        print(f"エラー: 結合結果の長さ ({len(data)} bytes) が"
              f"BUFR全長フィールド ({total} bytes) と一致しません")
        sys.exit(1)

    return data


def bench(label, fn, data, names):
    for _ in range(3):  # warmup (100回には含めない)
        fn(data)
    times = []
    for _ in range(100):
        t0 = time.perf_counter()
        fn(data)
        times.append(time.perf_counter() - t0)
    print(
        f"python {label}: median={statistics.median(times):.4f}s "
        f"min={min(times):.4f}s avg={statistics.fmean(times):.4f}s "
        f"(100 runs, {names})"
    )


def main():
    args = sys.argv[1:]
    if not args:
        mode = "json"
    elif args == ["--json"]:
        mode = "json"
    elif args == ["--geojson"]:
        mode = "geojson"
    else:
        print("使い方: python3 test.py [--json | --geojson]（デフォルトは --json）")
        sys.exit(1)

    # 選択した方だけを読み込む（純粋版だけでも --json が動くように）
    if mode == "geojson":
        from ixac41_geojson import parse_geojson as parse
    else:
        from ixac41 import parse_data as parse

    bins = sorted(HERE.glob("*.bin"))
    if not bins:
        print("テスト用 .bin がありません。同じフォルダに .bin を置いてから実行してください。")
        sys.exit(1)

    data = load_bufr(bins)
    label = " + ".join(p.name for p in bins)
    result_bytes = parse(data).encode()
    print(
        f"ok: {label} ({mode} {len(result_bytes)} bytes, "
        f"sha256 {hashlib.sha256(result_bytes).hexdigest()[:16]}...)"
    )

    bench(mode, parse, data, label)

    # 計測が全部終わってから結果を出力する（計測には含めない）
    out_name = "result.geojson" if mode == "geojson" else "result.json"
    (HERE / out_name).write_bytes(result_bytes)
    print(f"{out_name}に出力しました。")


if __name__ == "__main__":
    main()
