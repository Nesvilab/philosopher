package aba

import (
	"os"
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
