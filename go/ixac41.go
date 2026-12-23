// IXAC41（推計震度分布図BUFR）専用パーサー Go最適化版。
//
// parseData(data []byte) string  JSON文字列を返す。
// BUFRバイト列を直接読み、中間表現を経由しない。
// GeoJSON変換は含まない（GeoJSON版は ixac41_geojson.go）。
// 出力は Python 版（ixac41.py）と文字列まで完全一致。
// CLI: ixac41_go <file> / ixac41_go --bench <file> [runs]
// （--bench はJSON変換を warmup 3回+runs回測定）
//
// 最適化ポイント:
//   - 固定構造で直接読む、intensityTable は読み飛ばす
//   - ビット読みはビット位置から3バイト読んでシフトするだけ（補充ループなし）
//   - 2パス構成。1パス目で13ビット値を取り出しつつ震度別の件数を数え、
//     2パス目で震度ごとに確定した書き込み位置へ直接書く
//     （グループ別バッファの確保と、そこから出力へのコピーをなくす）
//   - 1メッシュは「コード10桁 + '", "'」の14バイト固定長。
//     8+4+2バイトの3回のストアで書く
//
// 時刻はBUFR内UTC→+9時間してJST。M127は "8+"、0は null。
// 電文の長さが第0節の全長と違う場合、読み取りが電文の末尾を越える場合、
// メッシュ番号や日時が範囲外の場合は {"status": "error"} を返す。
package main

import (
	"encoding/binary"
	"fmt"
	"os"
	"sort"
	"strconv"
	"strings"
	"time"
	"unsafe"
)

const errorJSON = `{"status": "error"}`

// 震度の生値 -> JSON表記（0.1単位、127=欠測）
var intensityStr [128]string

// 末尾2桁（half, quarter）+ `",` をリトルエンディアンで詰めたもの
var suffix [64]uint32

func init() {
	for i := 0; i < 127; i++ {
		intensityStr[i] = strconv.Itoa(i/10) + "." + strconv.Itoa(i%10)
	}
	intensityStr[127] = "null"
	for i := range suffix {
		suffix[i] = uint32('0'+i>>3) | uint32('0'+i&7)<<8 | '"'<<16 | ','<<24
	}
}

func appendHundredths(b *strings.Builder, v int) {
	if v < 0 {
		b.WriteByte('-')
		v = -v
	}
	ip, fp := v/100, v%100
	b.WriteString(strconv.Itoa(ip))
	b.WriteByte('.')
	switch {
	case fp == 0:
		b.WriteByte('0')
	case fp%10 == 0:
		b.WriteByte(byte('0' + fp/10))
	default:
		b.WriteByte(byte('0' + fp/10))
		b.WriteByte(byte('0' + fp%10))
	}
}

func daysInMonth(y, mo int) int {
	if mo == 2 && y%4 == 0 && (y%100 != 0 || y%400 == 0) {
		return 29
	}
	return [...]int{31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31}[mo-1]
}

// 実在する日時か
func validTime(y, mo, d, h, mi int) bool {
	return y >= 1 && mo >= 1 && mo <= 12 && d >= 1 && d <= daysInMonth(y, mo) &&
		h <= 23 && mi <= 59
}

// 日時は validTime で確認済みであること
func appendJst(b *strings.Builder, y, mo, d, h, mi int) {
	h += 9
	if h >= 24 {
		h -= 24
		d++
		if d > daysInMonth(y, mo) {
			d = 1
			mo++
			if mo > 12 {
				mo = 1
				y++
			}
		}
	}
	fmt.Fprintf(b, "%04d-%02d-%02d %02d:%02d", y, mo, d, h, mi)
}

type bitReader struct {
	data []byte
	pos  int // ビット位置
	end  int // 末尾の "7777" の直前のビット位置
}

// 残りが bits ビット以上あるか。read の前に必ず確認する
func (r *bitReader) has(bits int) bool { return r.pos+bits <= r.end }

// bits（最大16）ビット読む。末尾に "7777" があるので3バイト読んでも範囲内
func (r *bitReader) read(bits int) uint32 {
	b := r.data[r.pos>>3:]
	_ = b[2]
	w := uint32(b[0])<<16 | uint32(b[1])<<8 | uint32(b[2])
	v := w >> uint(24-r.pos&7-bits) & (1<<uint(bits) - 1)
	r.pos += bits
	return v
}

// 3次メッシュ1つ分
type block struct {
	head uint64 // コード先頭8桁（リトルエンディアン）
	n    int    // 4分の1メッシュの件数
}

// 1パス目: 全メッシュを展開し、counts に震度の生値ごとの件数を入れる。
// 電文が壊れていれば ok=false
func decode(r *bitReader, widths *[4]int, counts *[128]int) (values []uint16, blocks []block, ok bool) {
	if !r.has(widths[1]) {
		return nil, nil, false
	}
	est := (r.end - r.pos) / 13
	values = make([]uint16, est+1)
	blocks = make([]block, 0, est/12+16)
	n := 0
	for nMesh2 := r.read(widths[1]); nMesh2 > 0; nMesh2-- {
		if !r.has(22 + widths[2]) {
			return nil, nil, false
		}
		lat1, lon1 := r.read(7), r.read(7)
		lat2, lon2 := r.read(4), r.read(4)
		if lat1 > 99 || lon1 > 99 || lat2 > 9 || lon2 > 9 {
			return nil, nil, false
		}
		head := [8]byte{byte('0' + lat1/10), byte('0' + lat1%10),
			byte('0' + lon1/10), byte('0' + lon1%10),
			byte('0' + lat2), byte('0' + lon2)}
		for nMesh3 := r.read(widths[2]); nMesh3 > 0; nMesh3-- {
			if !r.has(8 + widths[3]) {
				return nil, nil, false
			}
			lat3, lon3 := r.read(4), r.read(4)
			nQuarter := int(r.read(widths[3]))
			if lat3 > 9 || lon3 > 9 || !r.has(nQuarter*13) {
				return nil, nil, false
			}
			head[6], head[7] = byte('0'+lat3), byte('0'+lon3)
			blocks = append(blocks, block{binary.LittleEndian.Uint64(head[:]), nQuarter})
			dst := values[n : n+nQuarter]
			n += nQuarter
			// 最内ループは状態をローカル変数に置く
			data, pos := r.data, r.pos
			for i := range dst {
				b := data[pos>>3:]
				_ = b[2]
				w := uint32(b[0])<<16 | uint32(b[1])<<8 | uint32(b[2])
				v := w >> uint(11-pos&7) & 8191
				pos += 13
				dst[i] = uint16(v)
				counts[v&127]++
			}
			r.pos = pos
		}
	}
	return values[:n], blocks, true
}

// 2パス目: header の後ろに meshes の中身と閉じ括弧を書いて完成させる
func writeJSON(header string, values []uint16, blocks []block, counts *[128]int) string {
	// グループの定型部分は1つ64バイト未満
	out := make([]byte, len(header)+128*64+len(values)*14)
	p := copy(out, header)

	// グループの先頭部分を書き、コードの書き込み位置を確定する
	// （震度の高い順、欠測は最後）
	var pos [128]int
	for i := 0; i < 128; i++ {
		raw := 126 - i
		if i == 127 {
			raw = 127
		}
		if counts[raw] == 0 {
			continue
		}
		p += copy(out[p:], `{"intensity": `)
		p += copy(out[p:], intensityStr[raw])
		p += copy(out[p:], `, "codes": ["`)
		pos[raw] = p
		// 最後の `", "`（4バイト）は `"]}, `（5バイト）になる
		p += counts[raw]*14 + 1
	}

	for _, b := range blocks {
		for _, v := range values[:b.n] {
			at := pos[v&127]
			pos[v&127] = at + 14
			dst := out[at : at+14]
			binary.LittleEndian.PutUint64(dst, b.head)
			binary.LittleEndian.PutUint32(dst[8:], suffix[v>>7&63])
			binary.LittleEndian.PutUint16(dst[12:], ' '|'"'<<8)
		}
		values = values[b.n:]
	}

	// 各グループの末尾を閉じる（pos はグループの終端まで進んでいる）
	total := 0
	for raw, n := range counts {
		if n > 0 {
			copy(out[pos[raw]-4:], `"]}, `)
			total += n
		}
	}
	if total > 0 {
		p -= 2 // 最後のグループの `, ` を上書きする
	}
	p += copy(out[p:], "]}")
	// out はこのあと変更しないので、コピーせずに文字列にする
	return unsafe.String(&out[0], p)
}

func parseData(data []byte) string {
	n := len(data)
	if n < 8 || string(data[:4]) != "BUFR" || string(data[n-4:]) != "7777" {
		return errorJSON
	}
	if n < 32 {
		return errorJSON
	}
	// 第0節の全長と合わなければ、欠落や重複がある
	if int(data[4])<<16|int(data[5])<<8|int(data[6]) != n {
		return errorJSON
	}
	// 発表時刻は第1節の17オクテット目まで
	section1Octet := int(data[8])<<16 | int(data[9])<<8 | int(data[10])
	if section1Octet < 17 {
		return errorJSON
	}
	center := "不明"
	if data[13] == 34 {
		center = "気象庁"
	}
	s3 := 8 + section1Octet
	if s3+11 > n {
		return errorJSON
	}
	section3Octet := int(data[s3])<<16 | int(data[s3+1])<<8 | int(data[s3+2])
	s4 := s3 + section3Octet
	if s4+8 > n {
		return errorJSON
	}
	var widths [4]int
	nWidths := 0
	hasAux := false
	for i := s3 + 7; i+1 < s4; i += 2 {
		v := int(data[i])<<8 | int(data[i+1])
		f, x, y := v>>14, (v>>8)&0x3f, v&0xff
		if f == 1 && y == 0 {
			// 次の記述子が反復回数: (0,31,1)=8bit, (0,31,2)=16bit, (0,31,3)=8bit
			nv := 0
			if i+3 < s4 {
				nv = int(data[i+2])<<8 | int(data[i+3])
			}
			if nv < 0x1f01 || nv > 0x1f03 {
				return errorJSON // 幅が分からない
			}
			if nWidths < 4 {
				widths[nWidths] = 8
				if nv == 0x1f02 {
					widths[nWidths] = 16
				}
				nWidths++
			}
		} else if f == 0 && x == 8 && y == 194 {
			hasAux = true
		}
	}
	if nWidths < 4 {
		return errorJSON
	}
	r := &bitReader{data: data, pos: (s4 + 4) * 8, end: (n - 4) * 8}
	// 階級震度テーブル（1件27ビット）は出力しないので読み飛ばす
	if !r.has(widths[0]) {
		return errorJSON
	}
	nTable := int(r.read(widths[0]))
	r.pos += nTable * 27
	// 訓練フラグ〜マグニチュードは固定長（102ビット、津波時は+46ビット）
	fixed := 102
	if hasAux {
		fixed = 148
	}
	if !r.has(fixed) {
		return errorJSON
	}

	isTraining := r.read(7) == 1
	oy, omo, od := int(r.read(12)), int(r.read(4)), int(r.read(6))
	oh, omi := int(r.read(5)), int(r.read(6))
	code := r.read(10)
	var point, azimuth, distance uint32
	if hasAux {
		r.read(7)
		point, azimuth, distance = r.read(10), r.read(16), r.read(13)
	}
	lat, lon := r.read(15), r.read(16)
	depth, mag := r.read(14), r.read(7)

	iy, imo, id := 2000+int(data[20]), int(data[21]), int(data[22])
	ih, imi := int(data[23]), int(data[24])
	if !validTime(iy, imo, id, ih, imi) || !validTime(oy, omo, od, oh, omi) {
		return errorJSON
	}
	var counts [128]int
	values, blocks, ok := decode(r, &widths, &counts)
	if !ok {
		return errorJSON
	}

	var out strings.Builder
	out.Grow(512)
	out.WriteString(`{"issue": {"creationCenter": "`)
	out.WriteString(center)
	out.WriteString(`", "dateTime": "`)
	appendJst(&out, iy, imo, id, ih, imi)
	out.WriteString(`", "isTraining": `)
	if isTraining {
		out.WriteString("true")
	} else {
		out.WriteString("false")
	}
	out.WriteString(`}, "earthquake": {"originTime": "`)
	appendJst(&out, oy, omo, od, oh, omi)
	out.WriteString(`", "hypocenter": {"code": `)
	if code == 1023 {
		out.WriteString("null")
	} else {
		out.WriteString(strconv.Itoa(int(code)))
	}
	out.WriteString(`, "latitude": `)
	if lat == 32767 {
		out.WriteString("null")
	} else {
		appendHundredths(&out, int(lat)-9000)
	}
	out.WriteString(`, "longitude": `)
	if lon == 65535 {
		out.WriteString("null")
	} else {
		appendHundredths(&out, int(lon)-18000)
	}
	out.WriteString(`, "depth": `)
	if depth == 16383 {
		out.WriteString("null")
	} else {
		out.WriteString(strconv.Itoa(int(depth)))
	}
	out.WriteString("}")
	if hasAux {
		out.WriteString(`, "auxiliary": {"pointCode": `)
		if point == 1023 {
			out.WriteString("null")
		} else {
			out.WriteString(strconv.Itoa(int(point)))
		}
		out.WriteString(`, "azimuth": `)
		if azimuth == 65535 {
			out.WriteString("null")
		} else {
			appendHundredths(&out, int(azimuth))
		}
		out.WriteString(`, "distance": `)
		if distance == 8191 {
			out.WriteString("null")
		} else {
			out.WriteString(strconv.Itoa(int(distance)))
		}
		out.WriteString("}")
	}
	out.WriteString(`, "magnitude": `)
	switch {
	case mag == 0:
		out.WriteString("null")
	case mag == 127:
		out.WriteString(`"8+"`)
	default:
		out.WriteString(intensityStr[mag])
	}
	out.WriteString(`}, "meshes": [`)
	return writeJSON(out.String(), values, blocks, &counts)
}

func benchOne(label string, runs int, fn func() string) {
	var result string
	for i := 0; i < 3; i++ {
		result = fn()
	}
	times := make([]float64, runs)
	for i := range times {
		t0 := time.Now()
		result = fn()
		times[i] = time.Since(t0).Seconds()
	}
	sort.Float64s(times)
	sum := 0.0
	for _, t := range times {
		sum += t
	}
	median := times[len(times)/2]
	if len(times)%2 == 0 {
		median = (times[len(times)/2-1] + times[len(times)/2]) / 2
	}
	_ = result
	fmt.Printf("go %s: median=%.4fs min=%.4fs avg=%.4fs (%d runs)\n",
		label, median, times[0], sum/float64(len(times)), runs)
}

func main() {
	args := os.Args[1:]
	bench := false
	if len(args) > 0 && args[0] == "--bench" {
		bench = true
		args = args[1:]
	}
	data, err := os.ReadFile(args[0])
	if err != nil {
		panic(err)
	}
	if bench {
		runs := 7
		if len(args) > 1 {
			runs, _ = strconv.Atoi(args[1])
		}
		benchOne("json", runs, func() string { return parseData(data) })
	} else {
		fmt.Println(parseData(data))
	}
}
