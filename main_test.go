package main

import (
	"bufio"
	"bytes"
	"compress/gzip"
	"errors"
	"fmt"
	"io"
	"math"
	"os"
	"strconv"
	"strings"
	"sync"
	"testing"
	"time"

	"github.com/brentp/vcfgo"
)

const smallestFilePath = "C:\\Users\\jdery\\GolandProjects\\example.vcf"
const smallFilePath = "C:\\Users\\jdery\\GolandProjects\\trio.2010_06.ychr.genotypes.vcf"
const mediumFilePath = "C:\\Users\\jdery\\GolandProjects\\CEU.trio.2010_03.genotypes.vcf"
const largeFilePath = "C:\\Users\\jdery\\GolandProjects\\ALL.chr22.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf"

const file = largeFilePath

func BenchmarkParse1(b *testing.B) {
	fileReader, _ := openFiles(file)
	measureExecutionTime(func() { parse1(fileReader) })
	b.Fail()
}

func BenchmarkParse2(b *testing.B) {
	fileReader, _ := openFiles(file)
	measureExecutionTime(func() { parse2(fileReader) })
	b.Fail()
}

func parse1(reader io.Reader) {
	rdr, _ := vcfgo.NewReader(reader, false)

	for variant := rdr.Read(); variant != nil; variant = rdr.Read() {
		//fmt.Println(variant)
	}
}

type Variant struct {
	LineNumber int               // the line number in the file
	Chromosome string            // 0
	Pos        uint64            // 1
	Id         string            // 2
	Reference  string            // 3
	Alternate  []string          // 4
	Quality    float32           // 5
	Filter     string            // 6
	Info       string            // 7
	Format     []string          // 8 - optional
	Samples    []*SampleGenotype // the rest of the fields
}

func parse2(reader io.Reader) {
	buffered := bufio.NewReaderSize(reader, 16*1024*1024)

	header, _ := parseHeader(buffered)

	var wg sync.WaitGroup
	lines := make(chan []byte, 256)

	// Start 4 worker goroutines
	for i := 0; i < 4; i++ {
		wg.Add(1)
		go func() {
			defer wg.Done()
			for line := range lines {
				fields := bytes.Split(line, []byte{'\t'})
				variant := getVariant(fields, header)

				process(variant)

				//// cleanup
				//for _, sample := range variant.Samples {
				//	samplePool.Put(sample)
				//}
			}
		}()
	}

	// Read lines and send to workers
	for line, err := buffered.ReadBytes('\n'); err == nil; line, err = buffered.ReadBytes('\n') {
		line = bytes.TrimRight(line, "\r\n")
		lines <- line
	}

	close(lines)
	wg.Wait()
}

func process(v *Variant) {
	_ = v
}

func getVariant(fields [][]byte, header *Header) *Variant {
	chromosome := string(fields[0])
	pos, _ := getPosition(fields[1])
	id := string(fields[2])
	reference := string(fields[3])
	alternates := strings.Split(string(fields[4]), ",")
	qual, _ := getQuality(fields[5])
	filter := string(fields[6])
	info := string(fields[7])
	format := strings.Split(string(fields[8]), ":")
	samples := header.parseSamples(format, fields[9:])

	return &Variant{
		Chromosome: chromosome,
		Pos:        pos,
		Id:         id,
		Reference:  reference,
		Alternate:  alternates,
		Quality:    qual,
		Filter:     filter,
		Info:       info,
		Format:     format,
		Samples:    samples,
	}
}

func getQuality(quality []byte) (float32, error) {
	if len(quality) == 1 && quality[0] == '.' {
		return math.MaxFloat32, nil
	} else {
		q, err := strconv.ParseFloat(string(quality), 32)
		if err != nil {
			return math.MaxFloat32, err
		}
		return float32(q), nil
	}
}

func getPosition(position []byte) (uint64, error) {
	return strconv.ParseUint(string(position), 10, 64)
}

func (h *Header) parseSamples(format []string, sampleString [][]byte) []*SampleGenotype {
	samples := make([]*SampleGenotype, len(sampleString))
	for i, sample := range sampleString {
		samples[i] = h.parseSample(format, sample)
	}
	return samples
}

var samplePool = &sync.Pool{
	New: func() interface{} {
		return NewSampleGenotype()
	},
}

func (h *Header) parseSample(format []string, s []byte) *SampleGenotype {
	//geno := h.getNewSampleGenotype(ii)
	//geno := getNewSampleGenotype()
	geno := NewSampleGenotype()

	var e error

	var i = 0
	values := bytes.SplitSeq(s, []byte{':'})
	for v := range values {
		field := format[i]
		switch field {
		case "GT":
			e = h.setSampleGT(geno, v)
		case "DP":
			e = h.setSampleDP(geno, v)
		case "GL":
			e = h.setSampleGL(geno, v, false)
		case "PL":
			e = h.setSampleGL(geno, v, true)
		case "GQ":
			if format, ok := h.SampleFormats[field]; ok {
				e = h.setSampleGQ(geno, v, format.Type)
			}
		}
		//geno.Fields[field] = value
		i++
	}
	_ = e
	return geno
}

//func (h *Header) getNewSampleGenotype(ii int) *SampleGenotype {
//	geno := h.SamplePool[ii]
//	geno.Phased = false
//	geno.GT = geno.GT[:0]
//	geno.DP = 0
//	geno.GL = geno.GL[:0]
//	geno.GQ = 0
//	geno.MQ = 0
//	return geno
//}

func getNewSampleGenotype() *SampleGenotype {
	genotype := samplePool.Get().(*SampleGenotype)

	genotype.Phased = false
	genotype.GT = genotype.GT[:0]
	genotype.DP = 0
	genotype.GL = genotype.GL[:0]
	genotype.GQ = 0
	genotype.MQ = 0
	//clear(genotype.Fields)

	return genotype
}

func (h *Header) setSampleDP(geno *SampleGenotype, value []byte) error {
	if len(value) == 0 || (len(value) == 1 && value[0] == '.') {
		return nil
	}
	v, err := strconv.Atoi(string(value))
	if err != nil {
		return err
	}
	geno.DP = v
	return nil
}

func (h *Header) setSampleGQ(geno *SampleGenotype, value []byte, Type string) error {
	if len(value) == 0 || (len(value) == 1 && value[0] == '.') {
		return nil
	}
	var v int
	var err error
	if Type == "Integer" {
		v, err = strconv.Atoi(string(value))
	} else if Type == "Float" {
		var f float64
		f, err = strconv.ParseFloat(string(value), 32)
		if err == nil {
			err = errors.New("setSampleGQ: GQ reported as float. rounding to int")
			v = int(math.Floor(f + 0.5))
		}
	}

	if err != nil {
		return err
	}
	geno.GQ = v
	return nil
}

func (h *Header) setSampleGL(geno *SampleGenotype, value []byte, isPL bool) error {
	if len(value) == 0 || (len(value) == 1 && value[0] == '.') {
		return nil
	}
	if len(geno.GL) != 0 {
		geno.GL = geno.GL[:0]
	}
	vals := bytes.SplitSeq(value, []byte{','})
	for val := range vals {
		v, err := strconv.ParseFloat(string(val), 64)
		if err != nil {
			return err
		}
		if isPL {
			v /= -10.0
		}
		geno.GL = append(geno.GL, int(v))
	}
	return nil
}

func (h *Header) setSampleGT(geno *SampleGenotype, value []byte) error {
	geno.Phased = bytes.Contains(value, []byte{'|'})

	sep := getSep(geno.Phased)

	alleles := bytes.SplitSeq(value, sep)
	for allele := range alleles {
		v, err := getAllele(allele)
		if err != nil {
			return err
		}
		geno.GT = append(geno.GT, v)
	}

	return nil
}

func getSep(phased bool) []byte {
	if phased {
		return []byte{'|'}
	} else {
		return []byte{'/'}
	}
}

func getAllele(allele []byte) (int, error) {
	if len(allele) == 1 {
		if allele[0] == '.' {
			return -1, nil
		} else {
			return int(allele[0] - '0'), nil
		}
	} else {
		return strconv.Atoi(string(allele))
	}
}

func openFiles(name string) (io.Reader, io.Reader) {
	plainReader, _ := os.Open(name)
	gzFile, _ := os.Open(name + ".gz")
	gzReader, _ := gzip.NewReader(gzFile)
	return plainReader, gzReader
}

func measureExecutionTime(fn func()) {
	start := time.Now()
	fn()
	elapsed := time.Since(start)
	fmt.Printf("Execution time: %s\n", elapsed)
}
