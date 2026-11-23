package fil

import (
	"fmt"
	"os"
	"testing"

	"github.com/Nesvilab/philosopher/lib/id"
	"github.com/Nesvilab/philosopher/lib/sys"
)

// A peptide whose ions give two proteins a weight above 0.5 is razor to the same protein on
// every run: the last of them in name order, as the first razor pass keeps the last one it visits.
func TestRazorFilter_TwoProteinsOverHalf(t *testing.T) {

	for run := 0; run < 20; run++ {
		t.Run(fmt.Sprint(run), func(t *testing.T) {

			// RazorFilter keeps its assignment in the workspace, so each run starts a fresh one
			t.Chdir(t.TempDir())
			os.Mkdir(sys.MetaDir(), sys.FilePermission())

			p := id.ProtXML{
				DecoyTag: "rev_",
				Groups: id.GroupList{
					{Proteins: id.ProtIDList{{
						ProteinName:         "sp|P2|B_HUMAN",
						TotalNumberPeptides: 1,
						GroupSiblingID:      "a",
						PeptideIons:         []id.PeptideIonIdentification{{PeptideSequence: "SHAREDPEPK", Charge: 2, Weight: 0.9, GroupWeight: 0.9}},
					}}},
					{Proteins: id.ProtIDList{{
						ProteinName:         "sp|P1|A_HUMAN",
						TotalNumberPeptides: 1,
						GroupSiblingID:      "a",
						PeptideIons:         []id.PeptideIonIdentification{{PeptideSequence: "SHAREDPEPK", Charge: 3, Weight: 0.6, GroupWeight: 0.6}},
					}}},
				},
			}

			p = RazorFilter(p)

			razor := map[string]bool{}
			for _, g := range p.Groups {
				for _, pr := range g.Proteins {
					razor[pr.ProteinName] = pr.PeptideIons[0].Razor == 1
				}
			}
			if !razor["sp|P2|B_HUMAN"] || razor["sp|P1|A_HUMAN"] {
				t.Fatalf("SHAREDPEPK is razor to %v, want only sp|P2|B_HUMAN", razor)
			}
		})
	}
}

// extractPSMfromPepXML keeps one PSM per spectrum, the last match in the list, and returns the
// kept PSMs in list order. That order decides which of several tied PSMs later represents a
// peptide or an ion, so it must not follow Go's random map order.
func TestExtractPSMfromPepXML_ListOrder(t *testing.T) {

	var peplist id.PepIDList
	for i := 0; i < 300; i++ {
		peplist = append(peplist, id.PeptideIdentification{
			Spectrum:     fmt.Sprintf("run.%05d.%05d.2", i, i),
			SpectrumFile: "run",
			Peptide:      "PEPTIDEK",
			Protein:      "sp|P1|A_HUMAN",
			Probability:  1,
		})
	}

	// a second hit to spectrum 7 comes last and replaces the first one
	second := peplist[7]
	second.Peptide = "PEPTIDER"
	peplist = append(peplist, second)

	// a PSM of a protein that is not in the list is dropped
	other := peplist[0]
	other.Spectrum = "run.99999.99999.2"
	other.Protein = "sp|P2|B_HUMAN"
	peplist = append(peplist, other)

	var want []int
	for i := 0; i < 300; i++ {
		if i != 7 {
			want = append(want, i)
		}
	}
	want = append(want, 300)

	pro := id.ProtIDList{{ProteinName: "sp|P1|A_HUMAN", UniqueStrippedPeptides: []string{"PEPTIDEK", "PEPTIDER"}}}

	for _, filter := range []string{"2d", "sequential"} {
		for run := 0; run < 5; run++ {
			got := extractPSMfromPepXML(filter, peplist, pro)
			if len(got) != len(want) {
				t.Fatalf("%s run %d: %d PSMs kept, want %d", filter, run, len(got), len(want))
			}
			for i, idx := range want {
				if got[i] != &peplist[idx] {
					t.Fatalf("%s run %d: PSM %d is %s %s, want %s %s", filter, run, i, got[i].Spectrum, got[i].Peptide, peplist[idx].Spectrum, peplist[idx].Peptide)
				}
			}
		}
	}
}

// Ions of the same peptide on the same spectrum, which differ only in their modifications,
// tie on every key of the q-value sort. PepXMLFDRFilter must still return them in the same
// order on every run.
func TestPepXMLFDRFilter_SameOrderEveryRun(t *testing.T) {

	input := make(map[string]id.PepIDListPtrs)
	for i := 0; i < 200; i++ {
		for _, mass := range []float64{1000.5, 1016.5} {
			psm := &id.PeptideIdentification{
				Spectrum:           fmt.Sprintf("run.%05d.%05d.2", i, i),
				SpectrumFile:       "run",
				Peptide:            "PEPTMIDEK",
				Protein:            "sp|P1|A_HUMAN",
				AssumedCharge:      2,
				CalcNeutralPepMass: mass,
				Probability:        1,
			}
			input[fmt.Sprintf("%s#%.4f", psm.Spectrum, mass)] = id.PepIDListPtrs{psm}
		}
	}

	first, _ := PepXMLFDRFilter(input, 0.01, "Ion", "rev_", "")
	if len(first) != 400 {
		t.Fatalf("%d ions passed the filter, want all 400", len(first))
	}
	for run := 0; run < 10; run++ {
		got, _ := PepXMLFDRFilter(input, 0.01, "Ion", "rev_", "")
		if len(got) != len(first) {
			t.Fatalf("run %d: %d ions, want %d", run, len(got), len(first))
		}
		for i := range got {
			if got[i] != first[i] {
				t.Fatalf("run %d: ion %d is %s %.1f, first run had %s %.1f", run, i, got[i].Spectrum, got[i].CalcNeutralPepMass, first[i].Spectrum, first[i].CalcNeutralPepMass)
			}
		}
	}
}

// A peptide or an ion is scored on its first PSM. Its other PSMs, which tie with it here,
// carry the same q-value, so a report that reads the q-value from any of them prints it.
func TestPepXMLFDRFilter_GroupQvalueOnEveryPSM(t *testing.T) {

	for _, level := range []string{"Peptide", "Ion"} {
		t.Run(level, func(t *testing.T) {

			input := make(map[string]id.PepIDListPtrs)
			add := func(peptide, protein string, prob float64, psms int) {
				for s := range psms {
					input[peptide] = append(input[peptide], &id.PeptideIdentification{
						Spectrum:           fmt.Sprintf("run.%s.%d.2", peptide, s),
						SpectrumFile:       "run",
						Peptide:            peptide,
						Protein:            protein,
						AssumedCharge:      2,
						CalcNeutralPepMass: 1000,
						Probability:        prob,
					})
				}
			}
			// decoys above every target give the targets a q-value above 0
			for i := range 5 {
				add(fmt.Sprintf("DECOY%dK", i), "rev_sp|D1|D_HUMAN", 0.99, 1)
			}
			for i := range 50 {
				add(fmt.Sprintf("PEPTIDE%dK", i), "sp|P1|A_HUMAN", 0.9-float64(i)*0.001, 3)
			}

			PepXMLFDRFilter(input, 0.5, level, "rev_", "")

			qvalue := func(psm *id.PeptideIdentification) float64 {
				if level == "Peptide" {
					return psm.PeptideQvalue
				}
				return psm.IonQvalue
			}
			for peptide, group := range input {
				want := qvalue(group[0])
				if peptide == "PEPTIDE0K" && want <= 0 {
					t.Fatalf("%s q-value %g, want above 0", peptide, want)
				}
				for i, psm := range group {
					if got := qvalue(psm); got != want {
						t.Errorf("%s PSM %d q-value %g, want %g like its first PSM", peptide, i, got, want)
					}
				}
			}
		})
	}
}
