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
		Sequence:    "ADKILKK",
		Protein:     nmi,
		Spc:         2,
		Probability: 0.99,
		ChargeState: map[uint8]uint8{2: 0},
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
// keeps its own row, protein, counts, charge states and probability, as it did before the join
// read I as L, rather than both rows taking the counts of whichever was read last
func TestSummarizeAttributes_TwoPeptidesDifferingInIAndL(t *testing.T) {

	local := t.TempDir()
	t.Chdir(local)
	writeDataset(t, local, "exp1", rep.PeptideEvidenceList{
		{Sequence: "ADKILKK", Protein: "sp|Q13287|NMI_HUMAN", Spc: 3, Probability: 0.99, ChargeState: map[uint8]uint8{2: 0}},
		{Sequence: "ADKLLKK", Protein: "sp|P99999|OTHER_HUMAN", Spc: 5, Probability: 0.95, ChargeState: map[uint8]uint8{3: 0}},
	})
	writeDataset(t, local, "exp2", rep.PeptideEvidenceList{
		{Sequence: "ADKLLKK", Protein: "sp|P99999|OTHER_HUMAN", Spc: 6, Probability: 0.9, ChargeState: map[uint8]uint8{4: 0}},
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

// The combined list holds both spellings, one data set searched as each, and the data set reports
// its peptide in the protein's spelling, ADKILKK: it counts once, on the row of that spelling, not
// on both rows
func TestSummarizeAttributes_BothSpellingsListed(t *testing.T) {

	local := t.TempDir()
	t.Chdir(local)
	writeDataset(t, local, "exp1", rep.PeptideEvidenceList{
		{Sequence: "ADKILKK", Protein: "sp|Q13287|NMI_HUMAN", Spc: 2, Probability: 0.99, ChargeState: map[uint8]uint8{2: 0}},
	})

	got := SummarizeAttributes(combinedRows("ADKILKK", "ADKLLKK"), map[string]rep.PSMEvidenceList{"exp1": nil}, local)

	if got[0].Sequence != "ADKILKK" || got[0].Spc["exp1"] != 2 {
		t.Errorf("ADKILKK row = %s %v, want ADKILKK exp1 2", got[0].Sequence, got[0].Spc)
	}
	if got[1].Sequence != "ADKLLKK" || got[1].Spc["exp1"] != 0 || got[1].Protein != "" {
		t.Errorf("ADKLLKK row = %s %v %q, want ADKLLKK, nothing counted, no protein", got[1].Sequence, got[1].Spc, got[1].Protein)
	}
}

// Two data sets report the peptide the search spelled ADKLLKK, one in the protein's spelling: both
// count on the one row, which takes the spelling of the data set visited last, by name
func TestSummarizeAttributes_DataSetsDisagreeOnSpelling(t *testing.T) {

	local := t.TempDir()
	t.Chdir(local)
	writeDataset(t, local, "exp1", rep.PeptideEvidenceList{{Sequence: "ADKILKK", Protein: "sp|Q13287|NMI_HUMAN", Spc: 2, Probability: 0.99}})
	writeDataset(t, local, "exp2", rep.PeptideEvidenceList{{Sequence: "ADKLLKK", Protein: "sp|Q13287|NMI_HUMAN", Spc: 3, Probability: 0.9}})

	for run := 0; run < 5; run++ {
		got := SummarizeAttributes(combinedRows("ADKLLKK"), map[string]rep.PSMEvidenceList{"exp1": nil, "exp2": nil}, local)[0]
		if got.Sequence != "ADKLLKK" || got.Spc["exp1"] != 2 || got.Spc["exp2"] != 3 || got.BestPSM != 0.99 {
			t.Fatalf("run %d: row = %s %v %v, want ADKLLKK exp1 2, exp2 3, 0.99", run, got.Sequence, got.Spc, got.BestPSM)
		}
	}
}

// A data set's decoy peptide, which its reports leave out, adds nothing to a target row
func TestSummarizeAttributes_DecoyPeptide(t *testing.T) {

	local := t.TempDir()
	t.Chdir(local)
	writeDataset(t, local, "exp1", rep.PeptideEvidenceList{
		{Sequence: "ADKLLKK", Protein: "rev_sp|P99999|X_HUMAN", Spc: 3, Probability: 0.9, IsDecoy: true},
		{Sequence: "PEPTLDEK", Protein: "rev_sp|P99998|Y_HUMAN", Spc: 4, Probability: 0.9, IsDecoy: true},
	})

	got := SummarizeAttributes(combinedRows("ADKILKK", "PEPTLDEK"), map[string]rep.PSMEvidenceList{"exp1": nil}, local)

	for _, row := range got {
		if row.Spc["exp1"] != 0 || row.Protein != "" {
			t.Errorf("%s row = %v %q, want nothing from the decoy", row.Sequence, row.Spc, row.Protein)
		}
	}
}
