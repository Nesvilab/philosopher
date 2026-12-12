package rep

import (
	"testing"

	"github.com/Nesvilab/philosopher/lib/id"
)

// The Class of a peptide.tsv row is the group, or the groups, the peptide passed the peptide
// FDR in: the filtered peptide list holds one entry per group a sequence passed in. It used to
// be the group of whichever PSM of the sequence came last, a group the peptide may never have
// passed in. Its Probability and Qvalue are those of the best of those groups, not of a PSM
// of the sequence in a group where the peptide failed, which carries that group's q-value.
func TestAssemblePeptideReport_ClassIsTheGroupsThePeptidePassedIn(t *testing.T) {

	pep := id.PepIDList{
		{Peptide: "SHAREDPEPK", Protein: "sp|P1|A_HUMAN", Class: "Mods=unmodified", Probability: 0.99, PeptideQvalue: 0},
		{Peptide: "SHAREDPEPK", Protein: "sp|P1|A_HUMAN", Class: "Mods=rare", Probability: 0.95, PeptideQvalue: 0.004},
		{Peptide: "OXIDIZEDMK", Protein: "sp|P1|A_HUMAN", Class: "Mods=common", Probability: 0.9, PeptideQvalue: 0.002},
		{Peptide: "NOGROUPK", Protein: "sp|P1|A_HUMAN", Probability: 0.9},
	}

	var e Evidence
	e.PSM = PSMEvidenceList{
		{Spectrum: "run.1.1.2", SpectrumFile: "run", Peptide: "SHAREDPEPK", Protein: "sp|P1|A_HUMAN", Class: "Mods=unmodified", Probability: 0.99},
		{Spectrum: "run.2.2.2", SpectrumFile: "run", Peptide: "SHAREDPEPK", Protein: "sp|P1|A_HUMAN", Class: "Mods=rare", Probability: 0.95, PeptideQvalue: 0.004},
		{Spectrum: "run.3.3.2", SpectrumFile: "run", Peptide: "OXIDIZEDMK", Protein: "sp|P1|A_HUMAN", Class: "Mods=common", Probability: 0.9, PeptideQvalue: 0.002},
		// the last and the best PSM of OXIDIZEDMK is unmodified, a group its peptide failed in
		{Spectrum: "run.4.4.2", SpectrumFile: "run", Peptide: "OXIDIZEDMK", Protein: "sp|P1|A_HUMAN", Class: "Mods=unmodified", Probability: 0.97, PeptideQvalue: 0.2},
		{Spectrum: "run.5.5.2", SpectrumFile: "run", Peptide: "NOGROUPK", Protein: "sp|P1|A_HUMAN", Probability: 0.9},
	}

	e.AssemblePeptideReport(pep, "rev_", true)

	want := map[string]struct {
		class       string
		probability float64
		qvalue      float64
	}{
		"SHAREDPEPK": {"Mods=rare, Mods=unmodified", 0.99, 0},
		"OXIDIZEDMK": {"Mods=common", 0.9, 0.002},
		"NOGROUPK":   {"", 0.9, 0},
	}
	if len(e.Peptides) != len(want) {
		t.Fatalf("%d peptides, want %d", len(e.Peptides), len(want))
	}
	for _, p := range e.Peptides {
		w := want[p.Sequence]
		if p.Class != w.class || p.Probability != w.probability || p.Qvalue != w.qvalue {
			t.Errorf("%s: Class %q, Probability %g, Qvalue %g; want %q, %g, %g", p.Sequence, p.Class, p.Probability, p.Qvalue, w.class, w.probability, w.qvalue)
		}
	}
}

// Without group FDR a peptide.tsv row takes its Probability and Qvalue from the best PSM of the
// sequence, as it always has.
func TestAssemblePeptideReport_UngroupedStatisticsFromThePSMs(t *testing.T) {

	pep := id.PepIDList{
		{Peptide: "PEPTIDEK", Protein: "sp|P1|A_HUMAN", Probability: 0.9, PeptideQvalue: 0.001},
	}

	var e Evidence
	e.PSM = PSMEvidenceList{
		{Spectrum: "run.1.1.2", SpectrumFile: "run", Peptide: "PEPTIDEK", Protein: "sp|P1|A_HUMAN", Probability: 0.8, PeptideQvalue: 0.001},
		{Spectrum: "run.2.2.2", SpectrumFile: "run", Peptide: "PEPTIDEK", Protein: "sp|P1|A_HUMAN", Probability: 0.85, PeptideQvalue: 0.001},
	}

	e.AssemblePeptideReport(pep, "rev_", false)

	if len(e.Peptides) != 1 || e.Peptides[0].Probability != 0.85 || e.Peptides[0].Qvalue != 0.001 {
		t.Errorf("peptides %+v, want PEPTIDEK at the best PSM's 0.85 and Qvalue 0.001", e.Peptides)
	}
}
