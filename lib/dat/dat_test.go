package dat_test

import (
	"github.com/Nesvilab/philosopher/lib/fas"
	"math"
	"testing"

	. "github.com/Nesvilab/philosopher/lib/dat"
	"github.com/Nesvilab/philosopher/lib/sys"
)

func TestBase_Fetch(t *testing.T) {
	type fields struct {
		UniProtDB string
		CrapDB    string
		TaDeDB    map[string]string
		Records   []Record
	}
	type args struct {
		id   string
		temp string
		iso  bool
		rev  bool
	}
	tests := []struct {
		name   string
		fields fields
		args   args
	}{
		{
			name: "Download human proteome",
			args: args{id: "UP000005640", temp: sys.GetTemp(), iso: false, rev: true},
		},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			d := &Base{
				UniProtDB: tt.fields.UniProtDB,
				CrapDB:    tt.fields.CrapDB,
				TaDeDB:    tt.fields.TaDeDB,
				Records:   tt.fields.Records,
			}
			d.Fetch(tt.args.id, "9606", tt.args.temp, tt.args.iso, tt.args.rev)
		})
	}
}

func TestBase_ProcessDB(t *testing.T) {
	type fields struct {
		UniProtDB string
		CrapDB    string
		TaDeDB    map[string]string
		Records   []Record
	}
	type args struct {
		file     string
		decoyTag string
	}
	tests := []struct {
		name   string
		fields fields
		args   args
	}{
		{
			name: "Testing Sequence Parsing - UniProt",
			args: args{file: "/tmp/UP000005640.fas", decoyTag: "rev_"},
		},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			len_records := ParseFile(tt.args.file, make(chan<- []fas.FastaEntry, 1024))
			if math.Abs(float64(len_records-20413)) > 100 {
				t.Errorf("Number of FASTA entries is incorrect, got %d, want around %d", len_records, 20413)
			}
		})
	}
}

func TestBase_Deploy(t *testing.T) {
	type fields struct {
		UniProtDB string
		CrapDB    string
		TaDeDB    map[string]string
		Records   []Record
	}
	type args struct {
		temp string
	}
	tests := []struct {
		name   string
		fields fields
		args   args
	}{
		{
			name: "Testing Crapome deployment",
			args: args{temp: sys.GetTemp()},
		},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			d := &Base{
				UniProtDB: tt.fields.UniProtDB,
				CrapDB:    tt.fields.CrapDB,
				TaDeDB:    tt.fields.TaDeDB,
				Records:   tt.fields.Records,
			}
			d.Deploy(tt.args.temp)
		})
	}
}

func TestProcessHeader_ProteinExistence(t *testing.T) {
	tests := []struct {
		name   string
		header string
		want   string
	}{
		{
			name:   "PE before SV",
			header: "sp|P04637|P53_HUMAN Cellular tumor antigen p53 OS=Homo sapiens OX=9606 GN=TP53 PE=1 SV=4",
			want:   "1:Experimental evidence at protein level",
		},
		{
			name:   "PE at the end",
			header: "sp|fragnovo1|FRAGNOVO_1 peptide 1 from FragNovo PE=2",
			want:   "2:Experimental evidence at transcript level",
		},
		{
			name:   "PE followed by OX and GN",
			header: "tr|A0A024R161|A0A024R161_HUMAN Guanine nucleotide-binding protein subunit gamma OS=Homo sapiens PE=3 OX=9606 GN=DNAJC25-GNG10",
			want:   "3:Protein inferred from homology",
		},
		{
			name:   "TYPE lookalike",
			header: "sp|fragnovo1|FRAGNOVO_1 peptide 1 from FragNovo TYPE=3 SV=1",
			want:   "",
		},
		{
			name:   "no PE",
			header: "sp|P04637|P53_HUMAN Cellular tumor antigen p53 OS=Homo sapiens OX=9606 GN=TP53 SV=4",
			want:   "",
		},
		{
			name:   "unknown PE level",
			header: "sp|P04637|P53_HUMAN Cellular tumor antigen p53 OS=Homo sapiens OX=9606 GN=TP53 PE=9 SV=4",
			want:   "",
		},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			r := ProcessHeader(tt.header, "", Classify(tt.header, "rev_"), "rev_", false)
			if r.ProteinExistence != tt.want {
				t.Errorf("ProteinExistence = %q, want %q", r.ProteinExistence, tt.want)
			}
		})
	}
}

func TestProcessHeader_EnsemblID(t *testing.T) {
	tests := []struct {
		name   string
		header string
		want   string
	}{
		{
			name:   "GENCODE, one-digit version",
			header: "ENSP00000312506.5|ENST00000308508.5|ENSG00000173546.7|OTTHUMG00000142836.1|OTTHUMT00000286472.1|CSPG4-201|CSPG4|2322|chr15:75674322-75675552:-|GN=CSPG4|chondroitin sulfate proteoglycan 4 PE=1",
			want:   "ENSP00000312506.5",
		},
		{
			name:   "GENCODE, two-digit version",
			header: "ENSP00000306285.13|ENST00000303177.13|ENSG00000171303.7|OTTHUMG00000013287.1|OTTHUMT00000036853.2|KCNK3-201|KCNK3|394|GN=KCNK3|potassium channel PE=1",
			want:   "ENSP00000306285.13",
		},
		{
			name:   "GENCODE decoy",
			header: "rev_ENSP00000306285.13|ENST00000303177.13|ENSG00000171303.7|KCNK3-201|KCNK3|394",
			want:   "ENSP00000306285.13",
		},
		{
			name:   "Ensembl, two-digit version",
			header: "ENSP00000283179.10 pep chromosome:GRCh38:1:100:200:1 gene:ENSG00000001.2",
			want:   "ENSP00000283179.10",
		},
		{
			name:   "Ensembl, no version",
			header: "ENSP00000283179 pep chromosome:GRCh38:1:100:200:1 gene:ENSG00000001",
			want:   "ENSP00000283179",
		},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			r := ProcessHeader(tt.header, "", Classify(tt.header, "rev_"), "rev_", false)
			if r.ID != tt.want {
				t.Errorf("ID = %q, want %q", r.ID, tt.want)
			}
			if r.EntryName != tt.want {
				t.Errorf("EntryName = %q, want %q", r.EntryName, tt.want)
			}
		})
	}
}

// Every header whose first word has exactly three '|' fields is read as UniProt's db|ACC|NAME,
// whatever its first field; a header of no other shape changes.
func TestProcessHeader_ThreeFields(t *testing.T) {
	tests := []struct {
		name, header                     string
		id, entryName, description, gene string
	}{
		{"custom database", "CUSTOM1|ACC1|NAME1 a custom protein OS=Homo sapiens GN=CUST1 PE=2",
			"ACC1", "NAME1", "a custom protein", "CUST1"},
		{"custom database, no tags", "mydb|ACC1|NAME1 a custom protein",
			"ACC1", "NAME1", "a custom protein", "ACC1"},
		{"custom decoy", "rev_CUSTOM1|ACC1|NAME1 a custom protein",
			"ACC1", "NAME1", "a custom protein", "ACC1"},
		{"Ensembl ids in three fields", "ENSP1|ENST1|ENSG1",
			"ENST1", "ENSG1", "", "ENST1"},
		{"UniProt, no description", "sp|P02768|ALBU_HUMAN",
			"P02768", "ALBU_HUMAN", "", "P02768"},
		{"UniProt, no tags", "sp|P02768|ALBU_HUMAN Albumin",
			"P02768", "ALBU_HUMAN", "Albumin", "P02768"},
		{"UniProt", "sp|P02768|ALBU_HUMAN Albumin OS=Homo sapiens OX=9606 GN=ALB PE=1 SV=2",
			"P02768", "ALBU_HUMAN", "Albumin", "ALB"},
		{"UniProt, four fields", "sp|P02768|ALBU_HUMAN|x Albumin OS=Homo sapiens GN=ALB PE=1",
			"P02768", "ALBU_HUMAN|x", "Albumin", "ALB"},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			r := ProcessHeader(tt.header, "", Classify(tt.header, "rev_"), "rev_", false)
			got := [4]string{r.ID, r.EntryName, r.ProteinName, r.GeneNames}
			want := [4]string{tt.id, tt.entryName, tt.description, tt.gene}
			if got != want {
				t.Errorf("(ID, EntryName, ProteinName, GeneNames) = %q, want %q", got, want)
			}
		})
	}
}

// A protein whose header names no gene is named by its Protein ID, or by its header's first word
// where the Protein ID is the whole header.
func TestProcessHeader_GeneFallback(t *testing.T) {
	tests := []struct{ name, header, gene string }{
		{"GENCODE gives its ENSG id",
			"ENSP00000306285.13|ENST00000303177.13|ENSG00000171303.7|OTTHUMG00000013287.1|OTTHUMT00000036853.2|KCNK3-201|KCNK3|394|GN=KCNK3|potassium channel PE=1",
			"ENSG00000171303.7"},
		{"UniProt without GN=", "sp|P00974|BPT1_BOVIN Pancreatic trypsin inhibitor OS=Bos taurus OX=9913 PE=1 SV=2", "P00974"},
		{"nuORF", "ENST00000000233.9_1_7:127229620-127230145:+|GN=ARF5 Out-of-Frame|nuORFdb_human PE=2",
			"ENST00000000233.9_1_7:127229620-127230145:+|GN=ARF5"},
		{"smORF", "BMS1P14_9:67334095-67328440:-|GN=BMS1P14|smORF_v4|Pseudogene| PE=2",
			"BMS1P14_9:67334095-67328440:-|GN=BMS1P14|smORF_v4|Pseudogene|"},
		{"generic, one word", "CUSTOM1", "CUSTOM1"},
		{"UniRef", "UniRef100_P02768 Cluster: Albumin", "UniRef100_P02768"},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			r := ProcessHeader(tt.header, "", Classify(tt.header, "rev_"), "rev_", false)
			if r.GeneNames != tt.gene {
				t.Errorf("GeneNames = %q, want %q", r.GeneNames, tt.gene)
			}
		})
	}
}
