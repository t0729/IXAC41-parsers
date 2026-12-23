"""IXAC41（推計震度分布図BUFR）専用パーサー Python最適化版。

parse_data(data: bytes) -> str  JSON文字列を返す。
BUFRバイト列を直接読み、中間表現を経由しない。
GeoJSON変換は含まない（GeoJSON版は ixac41_geojson.py）。
出力は素直版（ixac41_parser_user.py）と文字列まで完全一致する
（json.dumps の既定セパレータ ", " / ": " 形式を手動組み立てで再現）。

最適化ポイント:
- 記述子列の再帰解釈をやめ、IXAC41固定構造で直接読む
  （反復回数のビット幅と津波時補助表現の有無だけ第3節から取る）
- intensityTable は出力しないのでビットを読み飛ばす
- 4分の1メッシュ（half 3 + quarter 3 + 計測震度 7 = 13ビット）は、
  3次メッシュ1つ分をまとめて1つの整数にし、シフトだけで取り出す
  （1件ごとのバイト補充とアキュムレータの更新をなくす）
- 13ビット値をそのまま添字にする表を2つ使う。末尾2桁の文字列と、
  震度グループの append メソッド（1件ごとの分解と属性参照をなくす）
- meshes のグループ化は震度の生値を添字にしたリスト128本
  （辞書＋ソート不要で震度の高い順・欠測最後に並ぶ）
- JSONは手動組み立て（codes は '", "' で一括 join）。
  json.dumps より速いことを実測して採用（bench.py 参照）

時刻はBUFR内UTCなので+9時間してJSTで出す（気象庁仕様No.40102）。
マグニチュード127は "8+"、0は null。エラー時は {"status": "error"}。
電文の長さが第0節の全長と違う場合、読み取りが電文の末尾を越える場合、
メッシュ番号や日時が範囲外の場合もエラーにする。
"""
from datetime import datetime, timedelta

_COUNT_WIDTH = {(0, 31, 1): 8, (0, 31, 2): 16, (0, 31, 3): 8}
# 13ビット値（half 3 + quarter 3 + 計測震度 7）-> 末尾2桁
_SUFFIX = [f"{v >> 10}{v >> 7 & 7}" for v in range(8192)]
# 件数 -> 各13ビット値を取り出すシフト量（先頭の値から順）
_SHIFTS = [range(13 * (n - 1), -1, -13) for n in range(256)]
# 震度の生値 -> JSON表記（0.1単位、127=欠測は使わない）
_INTENSITY = [f"{i // 10}.{i % 10}" for i in range(127)]
_NINE_HOURS = timedelta(hours=9)
_ERROR = '{"status": "error"}'
def _fmt_hundredths(v):
    """0.01単位の整数を json.dumps の float 表記と同じ文字列にする。
    例: 2936 -> '29.36', 3400 -> '34.0', -50 -> '-0.5'"""
    if v < 0:
        sign, v = "-", -v
    else:
        sign = ""
    ip, fp = divmod(v, 100)
    if fp == 0:
        return f"{sign}{ip}.0"
    if fp % 10 == 0:
        return f"{sign}{ip}.{fp // 10}"
    return f"{sign}{ip}.{fp:02d}"


def parse_data(data):
    try:
        return _parse(data)
    except (IndexError, KeyError, ValueError):
        # 欠けた電文、想定外の記述子、不正な日時など
        return _ERROR


def _parse(data):
    if data[0:4] != b"BUFR" or data[-4:] != b"7777":
        return _ERROR
    if int.from_bytes(data[4:7], "big") != len(data):  # 全長が合わない
        return _ERROR

    # 第1節
    section1_octet = int.from_bytes(data[8:11], "big")
    section1 = data[8:8 + section1_octet]
    center = "気象庁" if section1[5] == 34 else "不明"
    year, month, day, hour, minute = section1[12:17]
    issue_dt = datetime(2000 + year, month, day, hour, minute) + _NINE_HOURS

    # 第3節: 反復回数のビット幅と津波時補助表現の有無だけ取る
    section3_start = 8 + section1_octet
    section3_octet = int.from_bytes(
        data[section3_start:section3_start + 3], "big")
    descriptors = []
    for i in range(section3_start + 7, section3_start + section3_octet - 1, 2):
        v = (data[i] << 8) | data[i + 1]
        descriptors.append((v >> 14, (v >> 8) & 0x3F, v & 0xFF))
    count_widths = [
        _COUNT_WIDTH[descriptors[i + 1]]
        for i, d in enumerate(descriptors)
        if d[0] == 1 and d[2] == 0
    ]
    w_table, w_mesh2, w_mesh3, w_quarter = count_widths[:4]
    has_aux = (0, 8, 194) in descriptors

    # 第4節
    section4_start = section3_start + section3_octet
    end = (len(data) - 4) * 8  # 末尾の "7777" の直前のビット位置
    pos = (section4_start + 4) * 8
    from_bytes = int.from_bytes

    def read(bits):
        nonlocal pos
        i = pos >> 3
        shift = 24 - (pos & 7) - bits
        pos += bits
        if pos > end:
            raise ValueError("unexpected end of data")
        return from_bytes(data[i:i + 3], "big") >> shift & ((1 << bits) - 1)

    # 階級震度テーブル（1件27ビット）は出力しないので読み飛ばす
    n_table = read(w_table)
    pos += n_table * 27

    is_training = "true" if read(7) == 1 else "false"
    y, mo, d = read(12), read(4), read(6)
    h, mi = read(5), read(6)
    origin_dt = datetime(y, mo, d, h, mi) + _NINE_HOURS

    code = read(10)
    code_s = "null" if code == 1023 else str(code)
    aux_s = ""
    if has_aux:
        read(7)  # 現象の位置の修飾
        point = read(10)
        azimuth = read(16)
        distance = read(13)
        aux_s = (
            ', "auxiliary": {"pointCode": '
            + ("null" if point == 1023 else str(point))
            + ', "azimuth": '
            + ("null" if azimuth == 65535 else _fmt_hundredths(azimuth))
            + ', "distance": '
            + ("null" if distance == 8191 else str(distance))
            + "}"
        )
    lat = read(15)
    lat_s = "null" if lat == 32767 else _fmt_hundredths(lat - 9000)
    lon = read(16)
    lon_s = "null" if lon == 65535 else _fmt_hundredths(lon - 18000)
    depth = read(14)
    depth_s = "null" if depth == 16383 else str(depth)
    mag = read(7)
    mag_s = "null" if mag == 0 else '"8+"' if mag == 127 else _INTENSITY[mag]

    groups = [[] for _ in range(128)]
    appends = [g.append for g in groups] * 64  # 添字は13ビット値
    suffix = _SUFFIX
    for _ in range(read(w_mesh2)):
        p1_lat = read(7)
        p1_lon = read(7)
        p2_lat = read(4)
        p2_lon = read(4)
        if p1_lat > 99 or p1_lon > 99 or p2_lat > 9 or p2_lon > 9:
            return _ERROR
        code_head = f"{p1_lat:02d}{p1_lon:02d}{p2_lat}{p2_lon}"
        for _ in range(read(w_mesh3)):
            p3 = read(8)
            p3_lat = p3 >> 4
            p3_lon = p3 & 15
            if p3_lat > 9 or p3_lon > 9:
                return _ERROR
            code3 = f"{code_head}{p3_lat}{p3_lon}"
            n_quarter = read(w_quarter)
            stop = pos + n_quarter * 13
            if stop > end:
                return _ERROR
            block = from_bytes(data[pos >> 3:(stop + 7) >> 3], "big") >> (-stop & 7)
            pos = stop
            for shift in (_SHIFTS[n_quarter] if n_quarter < 256 else
                          range(13 * (n_quarter - 1), -1, -13)):
                v = block >> shift & 8191
                appends[v](code3 + suffix[v])

    parts = [
        '{"issue": {"creationCenter": "', center,
        '", "dateTime": "', issue_dt.isoformat(" ", "minutes"),
        '", "isTraining": ', is_training,
        '}, "earthquake": {"originTime": "',
        origin_dt.isoformat(" ", "minutes"),
        '", "hypocenter": {"code": ', code_s,
        ', "latitude": ', lat_s,
        ', "longitude": ', lon_s,
        ', "depth": ', depth_s, "}",
        aux_s,
        ', "magnitude": ', mag_s,
        '}, "meshes": [',
    ]
    first = True
    for raw in range(126, -1, -1):
        codes = groups[raw]
        if codes:
            if first:
                first = False
            else:
                parts.append(", ")
            parts.append('{"intensity": ')
            parts.append(_INTENSITY[raw])
            parts.append(', "codes": ["')
            parts.append('", "'.join(codes))
            parts.append('"]}')
    if groups[127]:
        if not first:
            parts.append(", ")
        parts.append('{"intensity": null, "codes": ["')
        parts.append('", "'.join(groups[127]))
        parts.append('"]}')
    parts.append("]}")
    return "".join(parts)


