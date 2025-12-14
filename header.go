package main

import (
	"bufio"
	"encoding/csv"
	"fmt"
	"regexp"
	"strings"
)

type Info struct {
	Id          string
	Description string
	Number      string // A G R . ''
	Type        string // Integer, Float, Flag, Character, and String
	Source      string
	Version     string
}

func (i *Info) String() string {
	return fmt.Sprintf("##INFO=<ID=%s,Number=%s,Type=%s,Description=\"%s\",Source=\"%s\",Version=\"%s\">", i.Id, i.Number, i.Type, i.Description, i.Source, i.Version)
}

type Format struct {
	Id          string
	Description string
	Number      string // A G R . ''
	Type        string // Integer, Float, Flag, Character, and String
}

func (i *Format) String() string {
	return fmt.Sprintf("##INFO=<ID=%s,Number=%s,Type=%s,Description=\"%s\">", i.Id, i.Number, i.Type, i.Description)
}

type Meta struct {
	Id     string
	Type   string
	Number string
	Values []string
}

func (i *Meta) String() string {
	return fmt.Sprintf("##META=<ID=%s,Type=%s,Number=%s,Values=[%s]>", i.Id, i.Type, i.Number, strings.Join(i.Values, ","))
}

type SampleGenotype struct {
	GT     []int
	DP     int
	GL     []int
	GQ     int
	MQ     int
	Phased bool
	Fields map[string]string
}

func NewSampleGenotype() *SampleGenotype {
	return &SampleGenotype{
		GT: make([]int, 0, 2),
		GL: make([]int, 0, 3),
		//Fields: make(map[string]string),
	}
}

type Header struct {
	FileFormat string
	Assembly   string
	Infos      map[string]*Info
	Filters    map[string]string
	Alts       map[string]string
	// Samples
	SampleNames   []string
	HasFormat     bool
	SampleFormats map[string]*Format
	// Sample field format
	Samples map[string]string
	Metas   map[string]*Meta

	// Contigs is a list of maps of length, URL, etc.
	Contigs []map[string]string
	// Extra lines that are not parsed.
	Pedigrees []string
	Extras    []string

	//SamplePool []*SampleGenotype
}

func (h *Header) String() string {
	var sb strings.Builder

	sb.WriteString(fmt.Sprintf("##fileformat=VCFv%s\n", h.FileFormat))

	if h.Assembly != "" {
		sb.WriteString(fmt.Sprintf("##assembly=%s\n", h.Assembly))
	}

	for _, contig := range h.Contigs {
		pairs := make([]string, 0, len(contig))
		for k, v := range contig {
			pairs = append(pairs, fmt.Sprintf("%s=%s", k, v))
		}
		sb.WriteString(fmt.Sprintf("##contig=<%s>\n", strings.Join(pairs, ",")))
	}

	for _, info := range h.Infos {
		sb.WriteString(info.String() + "\n")
	}

	for id, desc := range h.Filters {
		sb.WriteString(fmt.Sprintf("##FILTER=<ID=%s,Description=\"%s\">\n", id, desc))
	}

	for id, desc := range h.Alts {
		sb.WriteString(fmt.Sprintf("##ALT=<ID=%s,Description=\"%s\">\n", id, desc))
	}

	for _, format := range h.SampleFormats {
		sb.WriteString(fmt.Sprintf("##FORMAT=<ID=%s,Number=%s,Type=%s,Description=\"%s\">\n",
			format.Id, format.Number, format.Type, format.Description))
	}

	for _, meta := range h.Metas {
		sb.WriteString(meta.String() + "\n")
	}

	for id, sample := range h.Samples {
		sb.WriteString(fmt.Sprintf("##SAMPLE=<ID=%s,%s>\n", id, sample))
	}

	for _, ped := range h.Pedigrees {
		sb.WriteString(ped + "\n")
	}

	for _, extra := range h.Extras {
		sb.WriteString(extra + "\n")
	}

	sb.WriteString("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT")
	for _, sample := range h.SampleNames {
		sb.WriteString("\t" + sample)
	}

	return sb.String()
}

func NewHeader() *Header {
	return &Header{
		Filters:       make(map[string]string),
		Infos:         make(map[string]*Info),
		SampleFormats: make(map[string]*Format),
		SampleNames:   make([]string, 0),
		Pedigrees:     make([]string, 0),
		Metas:         make(map[string]*Meta),
		Samples:       make(map[string]string),
		Alts:          make(map[string]string),
		Extras:        make([]string, 0),
		Contigs:       make([]map[string]string, 0),
	}
}

// TODO: make those work with any string order

var infoRegexp = regexp.MustCompile(`##INFO=<ID=(.+),Number=([\dAGR.]*),Type=(.*),Description="(.*)">`)
var formatRegexp = regexp.MustCompile(`##FORMAT=<ID=(.+),Number=([\dAGR.]*),Type=(.*),Description="(.*)">`)
var filterRegexp = regexp.MustCompile(`##FILTER=<ID=(.+),Description="(.*)">`)
var altRegexp = regexp.MustCompile(`##ALT=<ID=(.+),Description="(.*)">`)
var assemblyRegexp = regexp.MustCompile(`##assembly=(.+)`)
var contigRegexp = regexp.MustCompile(`contig=<.*((\w+)=([^,>]+))`)
var metaRegexp = regexp.MustCompile(`META=<ID=(.*?),Type=(.*?),Number=(.*?),Values=(.*?)>`)
var sampleRegexp = regexp.MustCompile(`SAMPLE=<ID=([^,>]+)`)
var pedRegexp = regexp.MustCompile(`PEDIGREE=<=([^,>]+)`)

var fileVersionRegexp = regexp.MustCompile(`##fileformat=VCFv(.+)`)

func parseHeader(buffered *bufio.Reader) (*Header, error) {
	var h = NewHeader()

	for line, err := buffered.ReadString('\n'); err == nil; line, err = buffered.ReadString('\n') {
		line = strings.TrimRight(line, "\r\n")

		if strings.HasPrefix(line, "##fileformat") {
			version, _ := parseHeaderFileVersion(line)
			h.FileFormat = version
		} else if strings.HasPrefix(line, "##INFO") {
			info, _ := parseHeaderInfo(line)
			if info != nil {
				h.Infos[info.Id] = info
			}
		} else if strings.HasPrefix(line, "##FILTER") {
			id, description, _ := parseHeaderFilter(line)
			if id != "" && description != "" {
				h.Filters[id] = description
			}
		} else if strings.HasPrefix(line, "##FORMAT") {
			format, _ := parseHeaderFormat(line)
			if format != nil {
				h.SampleFormats[format.Id] = format
			}
		} else if strings.HasPrefix(line, "##ALT") {
			id, description, _ := parseHeaderAlt(line)
			if id != "" && description != "" {
				h.Alts[id] = description
			}
		} else if strings.HasPrefix(line, "##assembly") {
			v, _ := parseHeaderAssembly(line)
			h.Assembly = v
		} else if strings.HasPrefix(line, "##contig") {
			contig, _ := parseHeaderContig(line)
			if contig != nil {
				if _, ok := contig["ID"]; ok {
					h.Contigs = append(h.Contigs, contig)
				}
			}
		} else if strings.HasPrefix(line, "##META") {
			meta, _ := parseHeaderMeta(line)
			if meta != nil {
				h.Metas[meta.Id] = meta
			}
		} else if strings.HasPrefix(line, "##SAMPLE") {
			sample, _ := parseHeaderSample(line)
			h.Samples[sample] = line
		} else if strings.HasPrefix(line, "##PEDIGREE") {
			h.Pedigrees = append(h.Pedigrees, line)
		} else if strings.HasPrefix(line, "#CHROM") {
			sampleNames, hasFormat, _ := parseSampleLine(line)
			h.SampleNames = sampleNames
			h.HasFormat = hasFormat
			//h.SamplePool = make([]*SampleGenotype, len(h.SampleNames))
			//for i := range h.SamplePool {
			//	h.SamplePool[i] = NewSampleGenotype()
			//}
			return h, nil
		} else if strings.HasPrefix(line, "##") {
			k, v, _ := parseHeaderExtraKV(line)
			if k != "" && v != "" {
				h.Extras = append(h.Extras, line)
			}
		} else {
			fmt.Printf("unexpected header line: %s\n", line)
		}
	}
	return nil, fmt.Errorf("unexpected EOF")
}

func parseHeaderInfo(info string) (*Info, error) {
	res := infoRegexp.FindStringSubmatch(info)
	if len(res) != 5 {
		return nil, fmt.Errorf("INFO error: %s, %v", info, res)
	}
	return &Info{
		Id:          res[1],
		Number:      res[2],
		Type:        res[3],
		Description: res[4],
	}, nil
}

func parseHeaderContig(contig string) (map[string]string, error) {
	vmap := make(map[string]string)
	contig = strings.TrimSuffix(strings.TrimPrefix(contig, "##contig=<"), ">")
	rdr := csv.NewReader(strings.NewReader(contig))
	rdr.LazyQuotes = true
	rdr.TrimLeadingSpace = true
	contigs, err := rdr.Read()

	for _, pair := range contigs {
		kv := strings.SplitN(pair, "=", 2)
		vmap[kv[0]] = kv[1]
	}
	return vmap, err
}

func parseHeaderExtraKV(kv string) (string, string, error) {
	kv = strings.TrimLeft(kv, "##")
	kv = strings.TrimLeft(kv, " ")
	kvpair := strings.SplitN(kv, "=", 2)

	if len(kvpair) != 2 {
		kvpair = append(kvpair, "")
		return "", "", fmt.Errorf("header error in extra field: %s", kv)
	}
	return kvpair[0], kvpair[1], nil
}

func parseHeaderFormat(line string) (*Format, error) {
	res := formatRegexp.FindStringSubmatch(line)
	if len(res) != 5 {
		return nil, fmt.Errorf("FORMAT error: %s", line)
	}
	return &Format{
		Id:          res[1],
		Number:      res[2],
		Type:        res[3],
		Description: res[4],
	}, nil
}

func parseHeaderFilter(line string) (string, string, error) {
	res := filterRegexp.FindStringSubmatch(line)
	if len(res) != 3 {
		return "", "", fmt.Errorf("FILTER error: %s", line)
	}
	return res[1], res[2], nil
}

func parseHeaderAlt(line string) (string, string, error) {
	res := altRegexp.FindStringSubmatch(line)
	if len(res) != 3 {
		return "", "", fmt.Errorf("ALT error: %s", line)
	}
	return res[1], res[2], nil
}

func parseHeaderAssembly(line string) (string, error) {
	res := assemblyRegexp.FindStringSubmatch(line)
	if len(res) != 2 {
		return "", fmt.Errorf("ASSEMBLY error: %s", line)
	}
	return res[1], nil
}

func parseHeaderMeta(line string) (*Meta, error) {
	res := metaRegexp.FindStringSubmatch(line)
	if len(res) != 5 {
		return nil, fmt.Errorf("META error: %s", line)
	}
	valuesString := res[4]
	valuesString = valuesString[1 : len(valuesString)-1]

	values := strings.Split(valuesString, ",")
	for i := range values {
		values[i] = strings.TrimSpace(values[i])
	}

	return &Meta{
		Id:     res[1],
		Type:   res[2],
		Number: res[3],
		Values: values,
	}, nil
}

// return just the sample id.
func parseHeaderSample(line string) (string, error) {
	res := sampleRegexp.FindStringSubmatch(line)
	if len(res) != 2 {
		return "", fmt.Errorf("SAMPLE error: %s", line)
	}
	return res[1], nil
}

func parseHeaderFileVersion(format string) (string, error) {
	res := fileVersionRegexp.FindStringSubmatch(format)
	if len(res) != 2 {
		return "-1", fmt.Errorf("file format error: %s", format)
	}

	return res[1], nil
}

func parseSampleLine(line string) ([]string, bool, error) {
	fields := strings.Split(line, "\t")
	hasFormat := len(fields) > 9 && fields[8] == "FORMAT"

	if hasFormat && len(fields) > 9 {
		return fields[9:], true, nil
	} else if !hasFormat && len(fields) > 8 {
		return fields[8:], false, nil
	} else {
		return []string{}, false, nil
	}
}
