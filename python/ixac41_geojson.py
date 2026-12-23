"""IXAC41（推計震度分布図BUFR）GeoJSON変換 Python最適化版。

parse_geojson(data: bytes) -> str  GeoJSON文字列を返す（震度ごとに
MultiPolygonへ集約、欠測nullは除外、座標は小数6桁固定）。
BUFRバイト列を直接読み、中間表現を経由しない。
JSON変換は含まない（純粋版は ixac41.py）。単体で動作する。

最適化ポイント:
- 記述子列の再帰解釈をやめ、IXAC41固定構造で直接読む
  （反復回数のビット幅と津波時補助表現の有無だけ第3節から取る）
- intensityTable と訓練フラグ〜マグニチュードは出力しないので
  ビットを読み飛ばす
- 4分の1メッシュは13ビット（half 3 + quarter 3 + 計測震度 7）を
  アキュムレータ方式でまとめて読む。最内ループはメソッド呼び出しなし
- メッシュコード文字列は作らず、1次〜4分の1の番号から格子番号を
  整数演算で直接求める。座標はマイクロ度の整数から小数6桁固定で書き、
  浮動小数点を使わない
- ポリゴンは座標文字列そのものではなく、区切り文字込みの
  「チャンク」10個の並びとして組み立てる:
    ,[[[経度, 緯度],[ 経度2, 緯度],[ 経度2, 緯度2],[ 経度, 緯度2],
    [ 経度, 緯度]]]
  チャンクは格子番号ごとに有限種類（最大41305種）しかないので、
  モジュールレベルのリストにキャッシュして使い回す
  （実際に現れた格子番号の分だけ生成する遅延キャッシュで、
  呼び出しをまたいで保持される）。震度グループごとにチャンクの
  参照をリストへ溜め、最後に join で1回だけ文字列化する。
  先頭ポリゴンの余分なカンマは join 後に1文字落とす
- グループ化は震度の生値を添字にしたリスト127本
  （辞書＋ソート不要で震度の高い順に並ぶ。欠測127は除外）

時刻・マグニチュード等はGeoJSONに出さない。エラー時は
{"status": "error"}。電文の長さが第0節の全長と違う場合、読み取りが
電文の末尾を越える場合、メッシュ番号が範囲外の場合もエラーにする。
"""

_ERROR = '{"status": "error"}'
_COUNT_WIDTH = {(0, 31, 1): 8, (0, 31, 2): 16, (0, 31, 3): 8}
# 震度の生値 -> JSON表記（0.1単位、127=欠測は使わない）
_INTENSITY = [f"{i // 10}.{i % 10}" for i in range(127)]
# (half<<3)|quarter -> 3次メッシュ内の格子オフセット。
# half・quarter は 1=南西, 2=南東, 3=北西, 4=北東。
# 緯度は7.5秒単位（=1/480度）、経度は11.25秒単位（=1/320度）の
# 格子番号で扱う（標準地域メッシュ / JIS X 0410）。
_DLAT = [0] * 64
_DLON = [0] * 64
for _h in range(1, 5):
    for _q in range(1, 5):
        _DLAT[(_h << 3) | _q] = ((_h - 1) // 2) * 2 + (_q - 1) // 2
        _DLON[(_h << 3) | _q] = ((_h - 1) % 2) * 2 + (_q - 1) % 2

# チャンクのキャッシュ。格子番号は
# 1次(7bit)*320 + 2次(4bit)*40 + 3次(4bit)*4 + オフセット(0..3)
# で最大41303、+1した側も含めて41305種しかない。
# _LON_A[u] = ",[[[<経度u>,"  _LON_C[u] = "<経度u>,"
# _LAT_B[u] = "<緯度u>],["    _LAT_D[u] = "<緯度u>]]]"
# AとC、BとDは常に対で生成するので、片方があればもう片方もある。
_LON_A = [None] * 41305
_LON_C = [None] * 41305
_LAT_B = [None] * 41305
_LAT_D = [None] * 41305


def parse_geojson(data):
    """BUFR -> GeoJSON文字列。震度ごとにMultiPolygonへ集約し、
    欠測（null）は除外する。座標は [経度, 緯度]、小数6桁固定、
    リングは南西→南東→北東→北西→南西。"""
    try:
        return _parse(data)
    except (IndexError, KeyError, ValueError):
        # 欠けた電文、想定外の記述子など
        return _ERROR


def _parse(data):
    if data[0:4] != b"BUFR" or data[-4:] != b"7777":
        return _ERROR
    if int.from_bytes(data[4:7], "big") != len(data):  # 全長が合わない
        return _ERROR

    section1_octet = int.from_bytes(data[8:11])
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
    w_table, w_mesh2, w_mesh3, w_quarter = count_widths[:4]
    has_aux = (0, 8, 194) in descriptors

    section4_start = section3_start + section3_octet
    # 末尾の "7777" の直前まで。越えて読むと IndexError になる
    buf = data[section4_start + 4:-4]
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

    skip(read(w_table) * 27)
    # 訓練フラグ〜マグニチュードはGeoJSONに出さないので読み飛ばす
    # 7+12+4+6+5+6（訓練・発生時刻）+10（震央コード）
    # +[7+10+16+13（津波時補助表現）]+15+16+14+7（緯度・経度・深さ・M）
    skip(7 + 12 + 4 + 6 + 5 + 6 + 10
         + (7 + 10 + 16 + 13 if has_aux else 0) + 15 + 16 + 14 + 7)

    groups = [[] for _ in range(127)]  # 欠測127は除外
    dlat_table = _DLAT
    dlon_table = _DLON
    lon_a = _LON_A
    lon_c = _LON_C
    lat_b = _LAT_B
    lat_d = _LAT_D
    for _ in range(read(w_mesh2)):
        p1_lat = read(7)
        p1_lon = read(7)
        p2_lat = read(4)
        p2_lon = read(4)
        if p1_lat > 99 or p1_lon > 99 or p2_lat > 9 or p2_lon > 9:
            return _ERROR
        lat_base = p1_lat * 320 + p2_lat * 40
        lon_base = p1_lon * 320 + p2_lon * 40
        for _ in range(read(w_mesh3)):
            p3_lat = read(4)
            p3_lon = read(4)
            if p3_lat > 9 or p3_lon > 9:
                return _ERROR
            lat3 = lat_base + p3_lat * 4
            lon3 = lon_base + p3_lon * 4
            for _ in range(read(w_quarter)):
                while accbits < 13:
                    acc = (acc << 8) | buf[idx]
                    idx += 1
                    accbits += 8
                accbits -= 13
                v = (acc >> accbits) & 8191
                acc &= (1 << accbits) - 1
                raw = v & 127
                if raw == 127:
                    continue
                key = v >> 7
                lat_u = lat3 + dlat_table[key]
                lon_u = lon3 + dlon_table[key]
                a = lon_a[lon_u]
                if a is None:
                    micro = 100000000 + lon_u * 3125
                    s = f"{micro // 1000000}.{micro % 1000000:06d}"
                    a = ",[[[" + s + ","
                    lon_a[lon_u] = a
                    lon_c[lon_u] = s + ","
                c2 = lon_c[lon_u + 1]
                if c2 is None:
                    micro = 100000000 + (lon_u + 1) * 3125
                    s = f"{micro // 1000000}.{micro % 1000000:06d}"
                    c2 = s + ","
                    lon_c[lon_u + 1] = c2
                    lon_a[lon_u + 1] = ",[[[" + s + ","
                c = lon_c[lon_u]
                b = lat_b[lat_u]
                if b is None:
                    micro = (lat_u * 1000000 + 240) // 480
                    s = f"{micro // 1000000}.{micro % 1000000:06d}"
                    b = s + "],["
                    lat_b[lat_u] = b
                    lat_d[lat_u] = s + "]]]"
                b2 = lat_b[lat_u + 1]
                if b2 is None:
                    micro = ((lat_u + 1) * 1000000 + 240) // 480
                    s = f"{micro // 1000000}.{micro % 1000000:06d}"
                    b2 = s + "],["
                    lat_b[lat_u + 1] = b2
                    lat_d[lat_u + 1] = s + "]]]"
                d = lat_d[lat_u]
                # ポリゴン1件 = チャンク10個（先頭カンマ込み）
                groups[raw].extend((a, b, c2, b, c2, b2, c, b2, c, d))

    parts = ['{"type":"FeatureCollection","features":[']
    first = True
    for raw in range(126, -1, -1):
        polys = groups[raw]
        if polys:
            if first:
                first = False
            else:
                parts.append(",")
            parts.append(
                '{"type":"Feature","properties":{"intensity":')
            parts.append(_INTENSITY[raw])
            parts.append(
                '},"geometry":{"type":"MultiPolygon","coordinates":[')
            # 先頭ポリゴンのカンマを落とす
            parts.append("".join(polys)[1:])
            parts.append("]}}")
    parts.append("]}")
    return "".join(parts)
