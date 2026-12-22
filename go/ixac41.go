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
//   - ビット読みは64bitアキュムレータ、4分の1メッシュは13ビット一括
//   - メッシュコードは文字列を作らず10バイト固定長で
//     グループ別 strings.Builder に直接書き込む
//   - グループ化は震度の生値を添字にした配列128本
//
// 時刻はBUFR内UTC→+9時間してJST。M127は "8+"、0は null。
package main

import (
	"fmt"
	"os"
	"sort"
	"strconv"
	"strings"
	"time"
)

var intensityStr [127]string

func init() {
	for i := 0; i < 127; i++ {
		intensityStr[i] = strconv.Itoa(i/10) + "." + strconv.Itoa(i%10)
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

func appendJst(b *strings.Builder, y, mo, d, h, mi int) {
	h += 9
	if h >= 24 {
		h -= 24
		dim := [...]int{31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31}[mo-1]
		if mo == 2 && y%4 == 0 && (y%100 != 0 || y%400 == 0) {
			dim++
		}
		d++
		if d > dim {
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
	data    []byte
	idx     int
	acc     uint64
	accbits int
}

func (r *bitReader) read(bits int) uint32 {
	for r.accbits < bits {
		r.acc = (r.acc << 8) | uint64(r.data[r.idx])
		r.idx++
		r.accbits += 8
	}
	r.accbits -= bits
	v := uint32(r.acc>>uint(r.accbits)) & ((1 << uint(bits)) - 1)
	if r.accbits > 0 {
		r.acc &= (1 << uint(r.accbits)) - 1
	} else {
		r.acc = 0
	}
	return v
}

func (r *bitReader) skip(bits int) {
	if bits <= r.accbits {
		r.accbits -= bits
		if r.accbits > 0 {
			r.acc &= (1 << uint(r.accbits)) - 1
		} else {
			r.acc = 0
		}
		return
	}
	bits -= r.accbits
	r.acc = 0
	r.accbits = 0
	r.idx += bits >> 3
	bits &= 7
	if bits > 0 {
		r.acc = uint64(r.data[r.idx] & byte((1<<uint(8-bits))-1))
		r.idx++
		r.accbits = 8 - bits
	}
}

func parseData(data []byte) string {
	n := len(data)
	if n < 8 || string(data[:4]) != "BUFR" || string(data[n-4:]) != "7777" {
		return `{"status": "error"}`
	}
	section1Octet := int(data[8])<<16 | int(data[9])<<8 | int(data[10])
	center := "不明"
	if data[13] == 34 {
		center = "気象庁"
	}
	s3 := 8 + section1Octet
	section3Octet := int(data[s3])<<16 | int(data[s3+1])<<8 | int(data[s3+2])
	var widths [4]int
	nWidths := 0
	hasAux := false
	for i := s3 + 7; i < s3+section3Octet-1; i += 2 {
		v := int(data[i])<<8 | int(data[i+1])
		f, x, y := v>>14, (v>>8)&0x3f, v&0xff
		if f == 1 && y == 0 {
			nv := int(data[i+2])<<8 | int(data[i+3])
			if nv&0xff == 2 {
				widths[nWidths] = 16
			} else {
				widths[nWidths] = 8
			}
			nWidths++
		} else if f == 0 && x == 8 && y == 194 {
			hasAux = true
		}
	}
	r := &bitReader{data: data, idx: s3 + section3Octet + 4}
	r.skip(int(r.read(widths[0])) * 27)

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

	var groups [128]strings.Builder
	est := ((n-4-r.idx)*8 + r.accbits) / 13
	for i := range groups {
		groups[i].Grow(est * 14 / 16)
	}
	var codeBuf [10]byte
	nMesh2 := r.read(widths[1])
	for a := uint32(0); a < nMesh2; a++ {
		p1Lat, p1Lon := r.read(7), r.read(7)
		codeBuf[0] = byte('0' + p1Lat/10)
		codeBuf[1] = byte('0' + p1Lat%10)
		codeBuf[2] = byte('0' + p1Lon/10)
		codeBuf[3] = byte('0' + p1Lon%10)
		codeBuf[4] = byte('0' + r.read(4))
		codeBuf[5] = byte('0' + r.read(4))
		nMesh3 := r.read(widths[2])
		for b := uint32(0); b < nMesh3; b++ {
			codeBuf[6] = byte('0' + r.read(4))
			codeBuf[7] = byte('0' + r.read(4))
			nQuarter := r.read(widths[3])
			for c := uint32(0); c < nQuarter; c++ {
				v := r.read(13)
				codeBuf[8] = byte('0' + (v >> 10))
				codeBuf[9] = byte('0' + ((v >> 7) & 7))
				g := &groups[v&127]
				if g.Len() > 0 {
					g.WriteString(", ")
				}
				g.WriteByte('"')
				g.Write(codeBuf[:])
				g.WriteByte('"')
			}
		}
	}

	var out strings.Builder
	total := 512
	for i := range groups {
		total += groups[i].Len() + 40
	}
	out.Grow(total)
	out.WriteString(`{"issue": {"creationCenter": "`)
	out.WriteString(center)
	out.WriteString(`", "dateTime": "`)
	appendJst(&out, 2000+int(data[20]), int(data[21]), int(data[22]),
		int(data[23]), int(data[24]))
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
	first := true
	for raw := 126; raw >= 0; raw-- {
		if groups[raw].Len() == 0 {
			continue
		}
		if !first {
			out.WriteString(", ")
		}
		first = false
		out.WriteString(`{"intensity": `)
		out.WriteString(intensityStr[raw])
		out.WriteString(`, "codes": [`)
		out.WriteString(groups[raw].String())
		out.WriteString("]}")
	}
	if groups[127].Len() > 0 {
		if !first {
			out.WriteString(", ")
		}
		out.WriteString(`{"intensity": null, "codes": [`)
		out.WriteString(groups[127].String())
		out.WriteString("]}")
	}
	out.WriteString("]}")
	return out.String()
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
