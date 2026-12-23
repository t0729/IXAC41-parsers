//go:build ignore

// IXAC41（推計震度分布図BUFR）GeoJSON変換 Go最適化版。
//
// parseGeoJSON(data []byte) string  GeoJSON文字列を返す（震度ごとに
// MultiPolygonへ集約、欠測nullは除外、座標は小数6桁固定）。
// BUFRバイト列を直接読み、中間表現を経由しない。
// JSON変換は含まない（純粋版は ixac41.go）。単体で動作する。
// 出力は Python 版（ixac41_geojson.py）と文字列まで完全一致する。
// CLI: ixac41_go_geojson <file> / ixac41_go_geojson --bench <file> [runs]
// （--bench はGeoJSON変換を warmup 3回+runs回測定）
//
// 電文の長さが第0節の全長と違う場合、読み取りが電文の末尾を越える場合、
// メッシュ番号が範囲外の場合は {"status": "error"} を返す。
//
// 同じフォルダの ixac41.go（純粋版）と package main が重なるため、
// このファイルには //go:build ignore を付け、ファイル名を指定して
// ビルドする: go build -o ixac41_go_geojson ixac41_geojson.go
//
// 最適化ポイント:
//   - 固定構造で直接読む、intensityTable と訓練フラグ〜
//     マグニチュードは読み飛ばす
//   - ビット読みは64bitアキュムレータ、4分の1メッシュは13ビット一括
//   - メッシュコード文字列は作らず、格子番号を整数演算で直接求める。
//     座標文字列は格子番号ごとに有限種類（最大41305種）しかないので、
//     init で全種類を事前計算してテーブル化する
//     （純粋版のバイナリには含まれない）
//   - 1パス目でメッシュを詰めた整数（震度・緯度格子・経度格子）として
//     保持しつつ震度ごとの出力バイト数を数え、出力全体を正確な
//     サイズで1回だけ確保する。2パス目で震度ごとの書き込み位置へ
//     ポリゴンを直接書く（グループ別バッファの再確保も、最後の
//     結合コピーもない）。ポリゴンは先頭カンマ込みで書き、
//     各Featureの先頭ポリゴンのカンマを後で '[' に書き換える
//   - グループ化は震度の生値を添字にした配列127本（欠測127は除外）
package main

import (
	"fmt"
	"os"
	"sort"
	"strconv"
	"time"
)

const errorJSON = `{"status": "error"}`

var intensityStr [127]string

// GeoJSON用: (half<<3)|quarter -> 3次メッシュ内の格子オフセット。
// half・quarter は 1=南西, 2=南東, 3=北西, 4=北東。
// 緯度は7.5秒単位（=1/480度）、経度は11.25秒単位（=1/320度）の
// 格子番号で扱う（標準地域メッシュ / JIS X 0410）。
var dLat, dLon [64]int

// 座標文字列テーブル。格子番号は
// 1次(7bit)*320 + 2次(4bit)*40 + 3次(4bit)*4 + オフセット(0..3)
// で最大41303、+1した側も含めて41305種しかない。
// 緯度は小数6桁固定で最大9バイト（整数部1〜2桁）、
// 経度は常に10バイト（整数部3桁）。
var latCoord [41305][9]byte
var latLen [41305]uint8
var lonCoord [41305][10]byte

// マイクロ度（度×10^6の整数）を小数6桁固定で buf に書き、長さを返す
func fmtMicro(buf []byte, micro int) int {
	ip, fp := micro/1000000, micro%1000000
	var tmp [4]byte
	tn := 0
	for {
		tmp[tn] = byte('0' + ip%10)
		tn++
		ip /= 10
		if ip == 0 {
			break
		}
	}
	n := 0
	for tn > 0 {
		tn--
		buf[n] = tmp[tn]
		n++
	}
	buf[n] = '.'
	n++
	for d := 100000; d >= 1; d /= 10 {
		buf[n] = byte('0' + fp/d%10)
		n++
	}
	return n
}

func init() {
	for i := 0; i < 127; i++ {
		intensityStr[i] = strconv.Itoa(i/10) + "." + strconv.Itoa(i%10)
	}
	for h := 1; h <= 4; h++ {
		for q := 1; q <= 4; q++ {
			dLat[(h<<3)|q] = ((h-1)/2)*2 + (q-1)/2
			dLon[(h<<3)|q] = ((h-1)%2)*2 + (q-1)%2
		}
	}
	for u := 0; u < 41305; u++ {
		latLen[u] = uint8(fmtMicro(latCoord[u][:], (u*1000000+240)/480))
		fmtMicro(lonCoord[u][:], 100000000+u*3125)
	}
}

type bitReader struct {
	data    []byte
	idx     int
	acc     uint64
	accbits int
	end     int // 末尾の "7777" の直前のビット位置
}

// 残りが bits ビット以上あるか。read / skip の前に必ず確認する
func (r *bitReader) has(bits int) bool {
	return r.idx*8-r.accbits+bits <= r.end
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

// 先頭カンマ込みポリゴン1件のバイト数。
// ,[[[ 経度,緯度 ],[ 経度2,緯度 ],[ 経度2,緯度2 ],[ 経度,緯度2 ],
// [ 経度,緯度 ]]] で、経度は10バイト固定、緯度だけ長さが変わる。
func polyLen(latU int) int {
	return 74 + 3*int(latLen[latU]) + 2*int(latLen[latU+1])
}

// 先頭カンマ込みポリゴン1件を dst に書き、書いたバイト数を返す
func writePoly(dst []byte, latU, lonU int) int {
	n := copy(dst, ",[[[")
	n += copy(dst[n:], lonCoord[lonU][:])
	dst[n] = ','
	n++
	n += copy(dst[n:], latCoord[latU][:latLen[latU]])
	n += copy(dst[n:], "],[")
	n += copy(dst[n:], lonCoord[lonU+1][:])
	dst[n] = ','
	n++
	n += copy(dst[n:], latCoord[latU][:latLen[latU]])
	n += copy(dst[n:], "],[")
	n += copy(dst[n:], lonCoord[lonU+1][:])
	dst[n] = ','
	n++
	n += copy(dst[n:], latCoord[latU+1][:latLen[latU+1]])
	n += copy(dst[n:], "],[")
	n += copy(dst[n:], lonCoord[lonU][:])
	dst[n] = ','
	n++
	n += copy(dst[n:], latCoord[latU+1][:latLen[latU+1]])
	n += copy(dst[n:], "],[")
	n += copy(dst[n:], lonCoord[lonU][:])
	dst[n] = ','
	n++
	n += copy(dst[n:], latCoord[latU][:latLen[latU]])
	n += copy(dst[n:], "]]]")
	return n
}

func parseGeoJSON(data []byte) string {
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
	section1Octet := int(data[8])<<16 | int(data[9])<<8 | int(data[10])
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
	r := &bitReader{data: data, idx: s4 + 4, end: (n - 4) * 8}
	if !r.has(widths[0]) {
		return errorJSON
	}
	tableBits := int(r.read(widths[0])) * 27
	if !r.has(tableBits) {
		return errorJSON
	}
	r.skip(tableBits)
	// 訓練フラグ〜マグニチュードはGeoJSONに出さないので読み飛ばす
	skipBits := 7 + 12 + 4 + 6 + 5 + 6 + 10 + 15 + 16 + 14 + 7
	if hasAux {
		skipBits += 7 + 10 + 16 + 13
	}
	if !r.has(skipBits + widths[1]) {
		return errorJSON
	}
	r.skip(skipBits)

	// 1パス目: メッシュを詰めた整数で保持し、震度ごとの
	// 出力バイト数を数える（欠測127は除外）
	est := ((n-4-r.idx)*8 + r.accbits) / 13
	recs := make([]uint64, 0, est)
	var counts, sizes [127]int
	nMesh2 := r.read(widths[1])
	for a := uint32(0); a < nMesh2; a++ {
		if !r.has(22 + widths[2]) {
			return errorJSON
		}
		p1Lat, p1Lon := int(r.read(7)), int(r.read(7))
		p2Lat, p2Lon := int(r.read(4)), int(r.read(4))
		if p1Lat > 99 || p1Lon > 99 || p2Lat > 9 || p2Lon > 9 {
			return errorJSON
		}
		latBase := p1Lat*320 + p2Lat*40
		lonBase := p1Lon*320 + p2Lon*40
		nMesh3 := r.read(widths[2])
		for b := uint32(0); b < nMesh3; b++ {
			if !r.has(8 + widths[3]) {
				return errorJSON
			}
			p3Lat, p3Lon := int(r.read(4)), int(r.read(4))
			nQuarter := r.read(widths[3])
			if p3Lat > 9 || p3Lon > 9 || !r.has(int(nQuarter)*13) {
				return errorJSON
			}
			lat3 := latBase + p3Lat*4
			lon3 := lonBase + p3Lon*4
			// 最内ループはアキュムレータをローカルに移して直接触る
			idx, acc, accbits := r.idx, r.acc, r.accbits
			for c := uint32(0); c < nQuarter; c++ {
				for accbits < 13 {
					acc = (acc << 8) | uint64(data[idx])
					idx++
					accbits += 8
				}
				accbits -= 13
				v := uint32(acc>>uint(accbits)) & 8191
				if accbits > 0 {
					acc &= (1 << uint(accbits)) - 1
				} else {
					acc = 0
				}
				raw := v & 127
				if raw == 127 {
					continue
				}
				key := v >> 7
				latU := lat3 + dLat[key]
				lonU := lon3 + dLon[key]
				recs = append(recs, uint64(raw)|uint64(latU)<<7|uint64(lonU)<<23)
				counts[raw]++
				sizes[raw] += polyLen(latU)
			}
			r.idx, r.acc, r.accbits = idx, acc, accbits
		}
	}

	// 出力全体を正確なサイズで確保し、Featureの定型部分と
	// 震度ごとの書き込み位置を決める。ポリゴン領域は先頭カンマ込みの
	// サイズで確保し、coordinates の '[' は後で書き換える。
	const head = `{"type":"FeatureCollection","features":[`
	const featHead = `{"type":"Feature","properties":{"intensity":`
	const featMid = `},"geometry":{"type":"MultiPolygon","coordinates":`
	total := len(head) + len("]}")
	nFeat := 0
	for raw := 0; raw < 127; raw++ {
		if counts[raw] == 0 {
			continue
		}
		nFeat++
		total += len(featHead) + len(intensityStr[raw]) + len(featMid) +
			sizes[raw] + len("]}}")
	}
	if nFeat > 1 {
		total += nFeat - 1 // Feature間のカンマ
	}
	buf := make([]byte, total)
	pos := copy(buf, head)
	var cursors, starts [127]int
	first := true
	for raw := 126; raw >= 0; raw-- {
		if counts[raw] == 0 {
			continue
		}
		if !first {
			buf[pos] = ','
			pos++
		}
		first = false
		pos += copy(buf[pos:], featHead)
		pos += copy(buf[pos:], intensityStr[raw])
		pos += copy(buf[pos:], featMid)
		cursors[raw] = pos
		starts[raw] = pos
		pos += sizes[raw]
		pos += copy(buf[pos:], "]}}")
	}
	copy(buf[pos:], "]}")

	// 2パス目: 震度ごとの位置へポリゴンを直接書く
	for _, rec := range recs {
		raw := rec & 127
		latU := int(rec>>7) & 0xffff
		lonU := int(rec >> 23)
		cursors[raw] += writePoly(buf[cursors[raw]:], latU, lonU)
	}
	// 先頭ポリゴンのカンマを coordinates の '[' に書き換える
	for raw := 0; raw < 127; raw++ {
		if counts[raw] > 0 {
			buf[starts[raw]] = '['
		}
	}
	return string(buf)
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
		benchOne("geojson", runs, func() string { return parseGeoJSON(data) })
	} else {
		fmt.Print(parseGeoJSON(data))
	}
}
