package aba

import (
	"os"
	"path/filepath"
	"testing"

	"github.com/Nesvilab/philosopher/lib/rep"
	"github.com/Nesvilab/philosopher/lib/sys"
)

// The combined list spells a peptide as the search did, ADKLLKK, from combined.pep.xml, while the
// data set reports it as N-myc-interactor holds it, ADKILKK. The combined report must find the
// data set's peptide all the same: it used to miss it, count nothing and leave the peptide out.
func TestSummarizeAttributes_ILSpellingOfTheProtein(t *testing.T) {

	local := t.TempDir()
	t.Chdir(local)
	if e := os.Mkdir("exp1", sys.FilePermission()); e != nil {
		t.Fatal(e)
	}
	if e := os.Chdir("exp1"); e != nil {
		t.Fatal(e)
	}
	os.Mkdir(sys.MetaDir(), sys.FilePermission())

	const nmi = "sp|Q13287|NMI_HUMAN"
	evi := rep.Evidence{PSM: rep.PSMEvidenceList{}, Ions: rep.IonEvidenceList{}, Peptides: rep.PeptideEvidenceList{{
		Sequence:         "ADKILKK",
		SearchedSequence: "ADKLLKK",
		Protein:          nmi,
		Spc:              2,
		Probability:      0.99,
		ChargeState:      map[uint8]uint8{2: 0},
	}}}
	evi.SerializeGranular()
	if e := os.Chdir(local); e != nil {
		t.Fatal(e)
	}

	evidences := rep.CombinedPeptideEvidenceList{{
		Sequence:          "ADKLLKK",
		Protein:           nmi,
		Spc:               map[string]int{},
		Intensity:         map[string]float64{},
		AssignedMassDiffs: map[string]uint8{},
		ChargeStates:      map[uint8]uint8{},
	}}
	got := SummarizeAttributes(evidences, map[string]rep.PSMEvidenceList{"exp1": nil}, local)[0]

	if got.Sequence != "ADKILKK" || got.Spc["exp1"] != 2 || len(got.ChargeStates) != 1 || got.BestPSM != 0.99 {
		t.Errorf("combined peptide = %s, spectral count %d, charge states %v, probability %v; want ADKILKK, 2, [2], 0.99",
			got.Sequence, got.Spc["exp1"], got.ChargeStates, got.BestPSM)
	}
}

// writeDataset writes, under local, the data set name holding peptides
func writeDataset(t *testing.T, local, name string, peptides rep.PeptideEvidenceList) {

	t.Helper()

	dir := filepath.Join(local, name)
	if e := os.MkdirAll(filepath.Join(dir, sys.MetaDir()), sys.FilePermission()); e != nil {
		t.Fatal(e)
	}
	t.Chdir(dir)
	evi := rep.Evidence{PSM: rep.PSMEvidenceList{}, Ions: rep.IonEvidenceList{}, Peptides: peptides}
	evi.SerializeGranular()
	t.Chdir(local)
}

// combinedRows is the combined list of the peptides sequences, as combined.pep.xml spells them
func combinedRows(sequences ...string) rep.CombinedPeptideEvidenceList {

	var rows rep.CombinedPeptideEvidenceList
	for _, s := range sequences {
		rows = append(rows, rep.CombinedPeptideEvidence{
			Sequence:          s,
			Spc:               map[string]int{},
			Intensity:         map[string]float64{},
			AssignedMassDiffs: map[string]uint8{},
			ChargeStates:      map[uint8]uint8{},
		})
	}
	return rows
}

// A search that tells I from L reports ADKILKK and ADKLLKK as two peptides, of two proteins: each
// keeps its own row, protein, counts, charge states and probability, rather than both rows taking
// the counts of whichever was read last
func TestSummarizeAttributes_TwoPeptidesDifferingInIAndL(t *testing.T) {

	local := t.TempDir()
	t.Chdir(local)
	writeDataset(t, local, "exp1", rep.PeptideEvidenceList{
		{Sequence: "ADKILKK", SearchedSequence: "ADKILKK", Protein: "sp|Q13287|NMI_HUMAN", Spc: 3, Probability: 0.99, ChargeState: map[uint8]uint8{2: 0}},
		{Sequence: "ADKLLKK", SearchedSequence: "ADKLLKK", Protein: "sp|P99999|OTHER_HUMAN", Spc: 5, Probability: 0.95, ChargeState: map[uint8]uint8{3: 0}},
	})
	writeDataset(t, local, "exp2", rep.PeptideEvidenceList{
		{Sequence: "ADKLLKK", SearchedSequence: "ADKLLKK", Protein: "sp|P99999|OTHER_HUMAN", Spc: 6, Probability: 0.9, ChargeState: map[uint8]uint8{4: 0}},
	})

	got := SummarizeAttributes(combinedRows("ADKILKK", "ADKLLKK"), map[string]rep.PSMEvidenceList{"exp1": nil, "exp2": nil}, local)

	il, ll := got[0], got[1]
	if il.Sequence != "ADKILKK" || il.Protein != "sp|Q13287|NMI_HUMAN" || il.Spc["exp1"] != 3 || il.Spc["exp2"] != 0 || len(il.ChargeStates) != 1 || il.BestPSM != 0.99 {
		t.Errorf("ADKILKK row = %s %s %v %v %v, want ADKILKK NMI exp1 3, exp2 0, charge [2], 0.99", il.Sequence, il.Protein, il.Spc, il.ChargeStates, il.BestPSM)
	}
	if ll.Sequence != "ADKLLKK" || ll.Protein != "sp|P99999|OTHER_HUMAN" || ll.Spc["exp1"] != 5 || ll.Spc["exp2"] != 6 || len(ll.ChargeStates) != 2 || ll.BestPSM != 0.95 {
		t.Errorf("ADKLLKK row = %s %s %v %v %v, want ADKLLKK OTHER exp1 5, exp2 6, charges [3 4], 0.95", ll.Sequence, ll.Protein, ll.Spc, ll.ChargeStates, ll.BestPSM)
	}
}

// The combined list holds ADKLLKK alone; exp1 identified only the paralog's ADKILKK, which the
// search reported as such and which did not reach the combined list: it adds nothing to the
// ADKLLKK row
func TestSummarizeAttributes_PeptideOfAnotherSpellingNotListed(t *testing.T) {

	local := t.TempDir()
	t.Chdir(local)
	writeDataset(t, local, "exp1", rep.PeptideEvidenceList{
		{Sequence: "ADKILKK", SearchedSequence: "ADKILKK", Protein: "sp|Q13287|NMI_HUMAN", Spc: 3, Probability: 0.99, ChargeState: map[uint8]uint8{2: 0}},
	})
	writeDataset(t, local, "exp2", rep.PeptideEvidenceList{
		{Sequence: "ADKLLKK", SearchedSequence: "ADKLLKK", Protein: "sp|P99999|OTHER_HUMAN", Spc: 5, Probability: 0.95, ChargeState: map[uint8]uint8{3: 0}},
	})

	got := SummarizeAttributes(combinedRows("ADKLLKK"), map[string]rep.PSMEvidenceList{"exp1": nil, "exp2": nil}, local)[0]

	if got.Sequence != "ADKLLKK" || got.Spc["exp1"] != 0 || got.Spc["exp2"] != 5 || len(got.ChargeStates) != 1 || got.BestPSM != 0.95 || got.Protein != "sp|P99999|OTHER_HUMAN" {
		t.Errorf("row = %s %s %v %v %v, want ADKLLKK OTHER exp1 0, exp2 5, charge [3], 0.95", got.Sequence, got.Protein, got.Spc, got.ChargeStates, got.BestPSM)
	}
}

// The combined list holds two spellings, ADKLLKK and ADKLIKK, and the data set reports, in the
// protein's spelling ADKILKK, the peptide the search reported as ADKLLKK: it counts on the
// ADKLLKK row only
func TestSummarizeAttributes_ThirdSpelling(t *testing.T) {

	local := t.TempDir()
	t.Chdir(local)
	writeDataset(t, local, "exp1", rep.PeptideEvidenceList{
		{Sequence: "ADKILKK", SearchedSequence: "ADKLLKK", Protein: "sp|Q13287|NMI_HUMAN", Spc: 4, Probability: 0.9, ChargeState: map[uint8]uint8{2: 0}},
	})

	got := SummarizeAttributes(combinedRows("ADKLLKK", "ADKLIKK"), map[string]rep.PSMEvidenceList{"exp1": nil}, local)

	if got[0].Sequence != "ADKILKK" || got[0].Spc["exp1"] != 4 {
		t.Errorf("ADKLLKK row = %s %v, want ADKILKK exp1 4", got[0].Sequence, got[0].Spc)
	}
	if got[1].Sequence != "ADKLIKK" || got[1].Spc["exp1"] != 0 || got[1].Protein != "" {
		t.Errorf("ADKLIKK row = %s %v %q, want ADKLIKK, nothing counted, no protein", got[1].Sequence, got[1].Spc, got[1].Protein)
	}
}

// Two data sets report the peptide the search spelled ADKLLKK, one in the protein's spelling: both
// count on the one row, which takes the spelling of the data set visited last, by name
func TestSummarizeAttributes_DataSetsDisagreeOnSpelling(t *testing.T) {

	local := t.TempDir()
	t.Chdir(local)
	writeDataset(t, local, "exp1", rep.PeptideEvidenceList{{Sequence: "ADKILKK", SearchedSequence: "ADKLLKK", Protein: "sp|Q13287|NMI_HUMAN", Spc: 2, Probability: 0.99}})
	writeDataset(t, local, "exp2", rep.PeptideEvidenceList{{Sequence: "ADKLLKK", SearchedSequence: "ADKLLKK", Protein: "sp|Q13287|NMI_HUMAN", Spc: 3, Probability: 0.9}})

	for run := 0; run < 5; run++ {
		got := SummarizeAttributes(combinedRows("ADKLLKK"), map[string]rep.PSMEvidenceList{"exp1": nil, "exp2": nil}, local)[0]
		if got.Sequence != "ADKLLKK" || got.Spc["exp1"] != 2 || got.Spc["exp2"] != 3 || got.BestPSM != 0.99 {
			t.Fatalf("run %d: row = %s %v %v, want ADKLLKK exp1 2, exp2 3, 0.99", run, got.Sequence, got.Spc, got.BestPSM)
		}
	}
}

// A peptide that has no search spelling recorded is joined on its own spelling
func TestSummarizeAttributes_NoSearchedSequence(t *testing.T) {

	local := t.TempDir()
	t.Chdir(local)
	writeDataset(t, local, "exp1", rep.PeptideEvidenceList{{Sequence: "PEPTLDEK", Protein: "sp|P99997|Z_HUMAN", Spc: 4, Probability: 0.9}})

	got := SummarizeAttributes(combinedRows("PEPTLDEK", "PEPTIDEK"), map[string]rep.PSMEvidenceList{"exp1": nil}, local)

	if got[0].Spc["exp1"] != 4 || got[1].Spc["exp1"] != 0 {
		t.Errorf("rows = %s %v, %s %v, want PEPTLDEK 4, PEPTIDEK 0", got[0].Sequence, got[0].Spc, got[1].Sequence, got[1].Spc)
	}
}

// A data set's decoy peptide, which its reports leave out, adds nothing to a target row
func TestSummarizeAttributes_DecoyPeptide(t *testing.T) {

	local := t.TempDir()
	t.Chdir(local)
	writeDataset(t, local, "exp1", rep.PeptideEvidenceList{
		{Sequence: "ADKILKK", SearchedSequence: "ADKLLKK", Protein: "rev_sp|P99999|X_HUMAN", Spc: 3, Probability: 0.9, IsDecoy: true},
		{Sequence: "PEPTLDEK", SearchedSequence: "PEPTLDEK", Protein: "rev_sp|P99998|Y_HUMAN", Spc: 4, Probability: 0.9, IsDecoy: true},
	})

	got := SummarizeAttributes(combinedRows("ADKLLKK", "PEPTLDEK"), map[string]rep.PSMEvidenceList{"exp1": nil}, local)

	for _, row := range got {
		if row.Spc["exp1"] != 0 || row.Protein != "" {
			t.Errorf("%s row = %v %q, want nothing from the decoy", row.Sequence, row.Spc, row.Protein)
		}
	}
}
