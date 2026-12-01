package fil

import (
	"fmt"
	"os"
	"path/filepath"
	"sort"
	"testing"

	"github.com/Nesvilab/philosopher/lib/cla"
	"github.com/Nesvilab/philosopher/lib/id"

	"github.com/parquet-go/parquet-go"
	"github.com/parquet-go/parquet-go/deprecated"
	"github.com/parquet-go/parquet-go/format"
)

// The peptide target-decoy file has one row per peptide of the peptide FDR, with the
// Probability and the decoy status of the PSM the peptide FDR scores the peptide on.
func TestWritePeptideTargetDecoy(t *testing.T) {

	var psms id.PepIDListPtrs
	add := func(peptide, protein string, prob float64, alternatives ...string) {
		psm := &id.PeptideIdentification{
			Spectrum:            fmt.Sprintf("run.%05d.%05d.2", len(psms), len(psms)),
			SpectrumFile:        "run",
			Peptide:             peptide,
			Protein:             protein,
			AssumedCharge:       2,
			Probability:         prob,
			AlternativeProteins: map[string]string{},
		}
		for _, a := range alternatives {
			psm.AlternativeProteins[a] = ""
		}
		psms = append(psms, psm)
	}

	// targets, two of them tied on Probability, one with several PSMs
	add("PEPTIDEAK", "sp|P1|A_HUMAN", 0.99)
	add("PEPTIDECK", "sp|P1|A_HUMAN", 0.95)
	add("PEPTIDEDK", "sp|P2|B_HUMAN", 0.95)
	add("PEPTIDEEK", "sp|P2|B_HUMAN", 0.40)
	add("PEPTIDEEK", "sp|P2|B_HUMAN", 0.90)
	add("PEPTIDEEK", "sp|P2|B_HUMAN", 0.60)
	// decoys, tied with each other and with a target
	add("KEDITPEPR", "rev_sp|P1|A_HUMAN", 0.95)
	add("KEDITPEPS", "rev_sp|P1|A_HUMAN", 0.30)
	add("KEDITPEPT", "rev_sp|P2|B_HUMAN", 0.30)
	// a decoy protein first, but also a target protein: a target
	add("SHAREDPEPK", "rev_sp|P3|C_HUMAN", 0.80, "rev_sp|P3|C_HUMAN", "sp|P4|D_HUMAN")
	// the best PSM is a decoy match, a lower one a target match: the peptide is scored on the decoy
	add("MIXEDPEPK", "sp|P5|E_HUMAN", 0.50)
	add("MIXEDPEPK", "rev_sp|P5|E_HUMAN", 0.70)

	peptides := GetUniquePeptides(psms)
	path := filepath.Join(t.TempDir(), PeptideTargetDecoyFile)

	targets, decoys, err := writePeptideTargetDecoy(peptides, "rev_", path)
	if err != nil {
		t.Fatalf("writePeptideTargetDecoy: %v", err)
	}
	if targets != 5 || decoys != 4 {
		t.Fatalf("%d targets and %d decoys, want 5 and 4", targets, decoys)
	}

	rows, err := parquet.ReadFile[peptideTargetDecoyRow](path)
	if err != nil {
		t.Fatalf("read %s: %v", path, err)
	}

	// the schema: three required columns, in this order
	f := openParquet(t, path)
	fields := f.Schema().Fields()
	wantNames := []string{"peptide", "probability", "is_decoy"}
	wantKinds := []parquet.Kind{parquet.ByteArray, parquet.Double, parquet.Boolean}
	if len(fields) != len(wantNames) {
		t.Fatalf("%d columns, want %d", len(fields), len(wantNames))
	}
	for i, field := range fields {
		if field.Name() != wantNames[i] {
			t.Errorf("column %d is %q, want %q", i, field.Name(), wantNames[i])
		}
		if !field.Required() {
			t.Errorf("column %q is not required", field.Name())
		}
		if field.Type().Kind() != wantKinds[i] {
			t.Errorf("column %q is %v, want %v", field.Name(), field.Type().Kind(), wantKinds[i])
		}
	}
	meta := f.Metadata()
	peptideColumn := meta.Schema[1]
	if _, ok := peptideColumn.LogicalType.Value.(*format.StringType); !ok {
		t.Errorf("column peptide has logical type %v, want STRING", peptideColumn.LogicalType.Value)
	}
	if ct, ok := peptideColumn.ConvertedType.Get(); !ok || ct != deprecated.UTF8 {
		t.Errorf("column peptide has converted type %v, want UTF8", ct)
	}
	for _, rg := range meta.RowGroups {
		for _, chunk := range rg.Columns {
			if chunk.MetaData.Codec != format.Snappy {
				t.Errorf("column %v is compressed with %v, want SNAPPY", chunk.MetaData.PathInSchema, chunk.MetaData.Codec)
			}
		}
	}

	want := map[string]peptideTargetDecoyRow{
		"PEPTIDEAK":  {"PEPTIDEAK", 0.99, false},
		"PEPTIDECK":  {"PEPTIDECK", 0.95, false},
		"PEPTIDEDK":  {"PEPTIDEDK", 0.95, false},
		"PEPTIDEEK":  {"PEPTIDEEK", 0.90, false},
		"KEDITPEPR":  {"KEDITPEPR", 0.95, true},
		"KEDITPEPS":  {"KEDITPEPS", 0.30, true},
		"KEDITPEPT":  {"KEDITPEPT", 0.30, true},
		"SHAREDPEPK": {"SHAREDPEPK", 0.80, false},
		"MIXEDPEPK":  {"MIXEDPEPK", 0.70, true},
	}
	if len(rows) != len(want) || len(peptides) != len(want) {
		t.Fatalf("%d rows and %d peptides, want %d", len(rows), len(peptides), len(want))
	}
	if !sort.SliceIsSorted(rows, func(i, j int) bool { return rows[i].Peptide < rows[j].Peptide }) {
		t.Errorf("rows are not sorted by peptide")
	}
	for _, row := range rows {
		w, ok := want[row.Peptide]
		if !ok {
			t.Errorf("unexpected row %v", row)
			continue
		}
		if row != w {
			t.Errorf("row %v, want %v", row, w)
		}
	}

	// the rows are what the peptide FDR counts: the first PSM of each group
	for peptide, group := range peptides {
		w := want[peptide]
		if group[0].Probability != w.Probability || cla.IsDecoyPSM(*group[0], "rev_") != w.IsDecoy {
			t.Errorf("%s is scored on a PSM of Probability %g, decoy %v; the row has %g, %v", peptide, group[0].Probability, cla.IsDecoyPSM(*group[0], "rev_"), w.Probability, w.IsDecoy)
		}
	}
	passed, _ := PepXMLFDRFilter(peptides, 1, "Peptide", "rev_", "")
	for _, psm := range passed {
		if w := want[psm.Peptide]; psm.Probability != w.Probability || cla.IsDecoyPSM(*psm, "rev_") != w.IsDecoy {
			t.Errorf("the peptide FDR scored %s on Probability %g, decoy %v; the row has %g, %v", psm.Peptide, psm.Probability, cla.IsDecoyPSM(*psm, "rev_"), w.Probability, w.IsDecoy)
		}
	}
}

// openParquet opens a parquet file to read its schema and metadata
func openParquet(t *testing.T, path string) *parquet.File {
	t.Helper()
	osFile, err := os.Open(path)
	if err != nil {
		t.Fatalf("open %s: %v", path, err)
	}
	t.Cleanup(func() { osFile.Close() })
	stat, err := osFile.Stat()
	if err != nil {
		t.Fatalf("stat %s: %v", path, err)
	}
	f, err := parquet.OpenFile(osFile, stat.Size())
	if err != nil {
		t.Fatalf("open %s as parquet: %v", path, err)
	}
	return f
}
