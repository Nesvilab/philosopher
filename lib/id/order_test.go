package id

import (
	"math"
	"slices"
	"testing"

	"github.com/Nesvilab/philosopher/lib/mod"
)

func TestPromotedProtein(t *testing.T) {

	tests := []struct {
		name            string
		targets         []string
		preferSwissProt bool
		want            string
	}{
		{"first SwissProt entry", []string{"sp|P3|C", "tr|Q1|T", "sp|P1|A", "sp|P2|B"}, true, "sp|P1|A"},
		{"no SwissProt entry", []string{"tr|Q3|C", "tr|Q1|A", "tr|Q2|B"}, true, "tr|Q1|A"},
		{"not UniProt", []string{"XP_0003", "XP_0001", "XP_0002"}, false, "XP_0001"},
		{"SwissProt not preferred", []string{"tr|Q1|A", "sp|P9|Z"}, false, "sp|P9|Z"},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			targets := make(map[string]string)
			for _, k := range tt.targets {
				targets[k] = "K#A"
			}
			for run := 0; run < 20; run++ {
				if got := promotedProtein(targets, tt.preferSwissProt); got != tt.want {
					t.Fatalf("run %d: promotedProtein = %s, want %s", run, got, tt.want)
				}
			}
		})
	}
}

// A decoy PSM whose alternatives hold several SwissProt targets is promoted to the same one,
// with that protein's flanking residues, on every run.
func TestPepXML4Serialiazation_PromoteProteinIDs_SameTargetEveryRun(t *testing.T) {

	for run := 0; run < 50; run++ {

		p := PepXML4Serialiazation{
			DecoyTag: "rev_",
			PeptideIdentification: PepIDListPtrs{
				{
					Protein: "rev_sp|P9|D_HUMAN",
					PrevAA:  []byte("M"),
					NextAA:  []byte("V"),
					AlternativeProteins: map[string]string{
						"sp|P3|C_HUMAN":     "K#S",
						"sp|P1|A_HUMAN":     "R#G",
						"sp|P2|B_HUMAN":     "K#A",
						"tr|Q1|T_HUMAN":     "-#M",
						"rev_sp|P8|E_HUMAN": "K#L",
					},
				},
			},
		}

		p.PromoteProteinIDs()

		psm := p.PeptideIdentification[0]
		if psm.Protein != "sp|P1|A_HUMAN" || string(psm.PrevAA) != "R" || string(psm.NextAA) != "G" {
			t.Fatalf("run %d: promoted to %s (%s.%s), want sp|P1|A_HUMAN (R.G)", run, psm.Protein, psm.PrevAA, psm.NextAA)
		}
		if got := psm.AlternativeProteins["rev_sp|P9|D_HUMAN"]; got != "M#V" {
			t.Fatalf("run %d: the replaced decoy is listed with %q, want %q", run, got, "M#V")
		}
	}
}

// When two pepXML files declare the same modification differently, the first file's
// definition is kept, not the one from whichever file finished parsing first.
func TestMergeModifications_FirstFileWins(t *testing.T) {

	first := map[string]mod.Modification{
		"M#15.9949": {Index: "M#15.9949", AminoAcid: "M", MassDiff: 15.9949, Variable: true},
	}
	second := map[string]mod.Modification{
		"M#15.9949": {Index: "M#15.9949", AminoAcid: "M", MassDiff: 15.9949, Variable: false},
		"C#57.0215": {Index: "C#57.0215", AminoAcid: "C", MassDiff: 57.0215, Variable: false},
	}

	merged := mergeModifications([]map[string]mod.Modification{first, second, nil})

	if len(merged) != 2 {
		t.Fatalf("merged %d modifications, want 2", len(merged))
	}
	if !merged["M#15.9949"].Variable {
		t.Errorf("M#15.9949 came from the second file, want the first file's definition")
	}
	if _, ok := merged["C#57.0215"]; !ok {
		t.Errorf("C#57.0215, declared only by the second file, is missing")
	}
}

func TestSortedSpectraAndIonForms(t *testing.T) {

	spectra := map[SpectrumType]int{
		{"run.00002.00002.2", "b"}: 0,
		{"run.00001.00001.3", "b"}: 0,
		{"run.00001.00001.3", "a"}: 0,
	}
	wantSpectra := []SpectrumType{
		{"run.00001.00001.3", "a"},
		{"run.00001.00001.3", "b"},
		{"run.00002.00002.2", "b"},
	}
	if got := SortedSpectra(spectra); !slices.Equal(got, wantSpectra) {
		t.Errorf("SortedSpectra = %v, want %v", got, wantSpectra)
	}

	ions := map[IonFormType]int{
		{"PEPTMK", 1000.5, 2}: 0,
		{"PEPTMK", 984.5, 2}:  0,
		{"PEPTMK", 984.5, 3}:  0,
		{"AAK", 300.1, 1}:     0,
	}
	wantIons := []IonFormType{
		{"AAK", 300.1, 1},
		{"PEPTMK", 984.5, 2},
		{"PEPTMK", 1000.5, 2},
		{"PEPTMK", 984.5, 3},
	}
	if got := SortedIonForms(ions); !slices.Equal(got, wantIons) {
		t.Errorf("SortedIonForms = %v, want %v", got, wantIons)
	}
}

// A probability the pepXML wrote as "nan" is read as NaN without an error, and is scored 0.
func TestZeroNaNProbabilities(t *testing.T) {

	list := PepIDList{{Probability: 0.9}, {Probability: math.NaN()}, {Probability: 0}, {Probability: math.NaN()}}

	if n := zeroNaNProbabilities(list); n != 2 {
		t.Errorf("%d PSMs zeroed, want 2", n)
	}
	for i, want := range []float64{0.9, 0, 0, 0} {
		if list[i].Probability != want {
			t.Errorf("PSM %d probability %g, want %g", i, list[i].Probability, want)
		}
	}
}
