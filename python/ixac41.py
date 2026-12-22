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
- 4分の1メッシュは13ビット（half 3 + quarter 3 + 計測震度 7）を
  アキュムレータ方式でまとめて読む。最内ループはメソッド呼び出しなし
- メッシュコードは接頭辞（8桁）＋事前生成した末尾2桁64種の連結。
  同一3次メッシュ内では64種をキャッシュして使い回す
- meshes のグループ化は震度の生値を添字にしたリスト128本
  （辞書＋ソート不要で震度の高い順・欠測最後に並ぶ）
- JSONは手動組み立て（codes は '", "' で一括 join）。
  json.dumps より速いことを実測して採用（bench.py 参照）

時刻はBUFR内UTCなので+9時間してJSTで出す（気象庁仕様No.40102）。
マグニチュード127は "8+"、0は null。エラー時は {"status": "error"}。
"""
from datetime import datetime, timedelta

_COUNT_WIDTH = {(0, 31, 1): 8, (0, 31, 2): 16, (0, 31, 3): 8}
# half(3bit)・quarter(3bit) の組み合わせ64種の末尾2桁
_SUFFIX = [f"{h}{q}" for h in range(8) for q in range(8)]
# 震度の生値 -> JSON表記（0.1単位、127=欠測は使わない）
_INTENSITY = [f"{i // 10}.{i % 10}" for i in range(127)]
_NINE_HOURS = timedelta(hours=9)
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
    if data[0:4] != b"BUFR" or data[-4:] != b"7777":
        return '{"status": "error"}'

    # 第1節
    section1_octet = int.from_bytes(data[8:11])
    section1 = data[8:8 + section1_octet]
    center = "気象庁" if section1[5] == 34 else "不明"
    year, month, day, hour, minute = section1[12:17]
    issue_dt = datetime(2000 + year, month, day, hour, minute) + _NINE_HOURS

    # 第3節: 反復回数のビット幅と津波時補助表現の有無だけ取る
    section3_start = 8 + section1_octet
    section3_octet = int.from_bytes(
        data[section3_start:section3_start + 3])
    descriptors = []
    for i in range(section3_start + 7, section3_start + section3_octet - 1, 2):
        v = (data[i] << 8) | data[i + 1]
        descriptors.append((v >> 14, (v >> 8) & 0x3F, v & 0xFF))
    count_widths = [
        _COUNT_WIDTH[descriptors[i + 1]]
        for i, d in enumerate(descriptors)
        if d[0] == 1 and d[2] == 0
    ]
    w_table, w_mesh2, w_mesh3, w_quarter = count_widths
    has_aux = (0, 8, 194) in descriptors

    # 第4節
    section4_start = section3_start + section3_octet
    section4_octet = int.from_bytes(
        data[section4_start:section4_start + 3])
    buf = data[section4_start + 4:section4_start + section4_octet]
    idx = 0
    acc = 0
    accbits = 0

    def read(bits):
        nonlocal idx, acc, accbits
        while accbits < bits:
            acc = (acc << 8) | buf[idx]
            idx += 1
            accbits += 8
        accbits -= bits
        value = (acc >> accbits) & ((1 << bits) - 1)
        acc &= (1 << accbits) - 1
        return value

    def skip(bits):
        nonlocal idx, acc, accbits
        if bits <= accbits:
            accbits -= bits
            acc &= (1 << accbits) - 1
            return
        bits -= accbits
        acc = 0
        accbits = 0
        idx += bits >> 3
        bits &= 7
        if bits:
            acc = buf[idx] & ((1 << (8 - bits)) - 1)
            idx += 1
            accbits = 8 - bits

    # 階級震度テーブル（1件27ビット）は出力しないので読み飛ばす
    skip(read(w_table) * 27)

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
    suffix = _SUFFIX
    for _ in range(read(w_mesh2)):
        p1_lat = read(7)
        p1_lon = read(7)
        p2_lat = read(4)
        p2_lon = read(4)
        code_head = f"{p1_lat:02d}{p1_lon:02d}{p2_lat}{p2_lon}"
        for _ in range(read(w_mesh3)):
            p3_lat = read(4)
            p3_lon = read(4)
            code3 = f"{code_head}{p3_lat}{p3_lon}"
            cache = [None] * 64
            n_quarter = read(w_quarter)
            for _ in range(n_quarter):
                while accbits < 13:
                    acc = (acc << 8) | buf[idx]
                    idx += 1
                    accbits += 8
                accbits -= 13
                v = (acc >> accbits) & 8191
                acc &= (1 << accbits) - 1
                key = v >> 7
                code_str = cache[key]
                if code_str is None:
                    code_str = code3 + suffix[key]
                    cache[key] = code_str
                groups[v & 127].append(code_str)

    parts = [
        '{"issue": {"creationCenter": "', center,
        '", "dateTime": "', issue_dt.strftime("%Y-%m-%d %H:%M"),
        '", "isTraining": ', is_training,
        '}, "earthquake": {"originTime": "',
        origin_dt.strftime("%Y-%m-%d %H:%M"),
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


