package rep

import (
	"testing"

	"github.com/Nesvilab/philosopher/lib/id"
)

// The Class of a peptide.tsv row is the group, or the groups, the peptide passed the peptide
// FDR in: the filtered peptide list holds one entry per group a sequence passed in. It used to
// be the group of whichever PSM of the sequence came last, a group the peptide may never have
// passed in.
func TestAssemblePeptideReport_ClassIsTheGroupsThePeptidePassedIn(t *testing.T) {

	pep := id.PepIDList{
		{Peptide: "SHAREDPEPK", Protein: "sp|P1|A_HUMAN", Class: "Mods=unmodified", Probability: 0.99},
		{Peptide: "SHAREDPEPK", Protein: "sp|P1|A_HUMAN", Class: "Mods=rare", Probability: 0.95},
		{Peptide: "OXIDIZEDMK", Protein: "sp|P1|A_HUMAN", Class: "Mods=common", Probability: 0.9},
		{Peptide: "NOGROUPK", Protein: "sp|P1|A_HUMAN", Probability: 0.9},
	}

	var e Evidence
	e.PSM = PSMEvidenceList{
		{Spectrum: "run.1.1.2", SpectrumFile: "run", Peptide: "SHAREDPEPK", Protein: "sp|P1|A_HUMAN", Class: "Mods=unmodified", Probability: 0.99},
		{Spectrum: "run.2.2.2", SpectrumFile: "run", Peptide: "SHAREDPEPK", Protein: "sp|P1|A_HUMAN", Class: "Mods=rare", Probability: 0.95},
		// the last PSM of OXIDIZEDMK is unmodified, a group its peptide did not pass in
		{Spectrum: "run.3.3.2", SpectrumFile: "run", Peptide: "OXIDIZEDMK", Protein: "sp|P1|A_HUMAN", Class: "Mods=common", Probability: 0.9},
		{Spectrum: "run.4.4.2", SpectrumFile: "run", Peptide: "OXIDIZEDMK", Protein: "sp|P1|A_HUMAN", Class: "Mods=unmodified", Probability: 0.5},
		{Spectrum: "run.5.5.2", SpectrumFile: "run", Peptide: "NOGROUPK", Protein: "sp|P1|A_HUMAN", Probability: 0.9},
	}

	e.AssemblePeptideReport(pep, "rev_")

	want := map[string]string{
		"SHAREDPEPK": "Mods=rare, Mods=unmodified",
		"OXIDIZEDMK": "Mods=common",
		"NOGROUPK":   "",
	}
	if len(e.Peptides) != len(want) {
		t.Fatalf("%d peptides, want %d", len(e.Peptides), len(want))
	}
	for _, p := range e.Peptides {
		if p.Class != want[p.Sequence] {
			t.Errorf("%s: Class %q, want %q", p.Sequence, p.Class, want[p.Sequence])
		}
	}
}
