package rep

import (
	"math"
	"slices"
	"testing"

	"github.com/Nesvilab/philosopher/lib/id"
)

// The Class of a peptide.tsv row is the group of the entry the peptide FDR scored the sequence
// on, the group it was filed under. It used to be the group of whichever PSM of the sequence came
// last, a form of the sequence in any other group. Should the filtered list hold several entries
// of a sequence, as the PSM list --inference hands over does, the best one gives the group, in
// whatever order they come: a tie on Probability goes to the lower Expectation, a NaN counting as
// the worst, and a tie on both to the first spectrum, the order the filter sorts PSMs in.
func TestAssemblePeptideReport_ClassIsTheGroupOfTheScoredEntry(t *testing.T) {

	pep := id.PepIDList{
		{Spectrum: "run.1.1.2", SpectrumFile: "run", Peptide: "SHAREDPEPK", Protein: "sp|P1|A_HUMAN", Class: "Mods=rare", Probability: 0.99, PeptideQvalue: 0.001},
		{Spectrum: "run.3.3.2", SpectrumFile: "run", Peptide: "OXIDIZEDMK", Protein: "sp|P1|A_HUMAN", Class: "Mods=common", Probability: 0.9, PeptideQvalue: 0.002},
		{Spectrum: "run.5.5.2", SpectrumFile: "run", Peptide: "NOGROUPK", Protein: "sp|P1|A_HUMAN", Probability: 0.9},
		// two entries of one sequence, the best rare
		{Spectrum: "run.8.8.2", SpectrumFile: "run", Peptide: "MULTIK", Protein: "sp|P1|A_HUMAN", Class: "Mods=rare", Probability: 0.99},
		{Spectrum: "run.9.9.2", SpectrumFile: "run", Peptide: "MULTIK", Protein: "sp|P1|A_HUMAN", Class: "Mods=unmodified", Probability: 0.90},
		// two entries of one sequence, tied
		{Spectrum: "run.7.7.2", SpectrumFile: "run", Peptide: "TIEDK", Protein: "sp|P1|A_HUMAN", Class: "Mods=unmodified", Probability: 0.95},
		{Spectrum: "run.6.6.2", SpectrumFile: "run", Peptide: "TIEDK", Protein: "sp|P1|A_HUMAN", Class: "Mods=common", Probability: 0.95},
		// two entries of one sequence tied on Probability, the later spectrum the better Expectation
		{Spectrum: "run.10.10.2", SpectrumFile: "run", Peptide: "BESTEXPK", Protein: "sp|P1|A_HUMAN", Class: "Mods=common", Probability: 0.95, Expectation: 0.05},
		{Spectrum: "run.11.11.2", SpectrumFile: "run", Peptide: "BESTEXPK", Protein: "sp|P1|A_HUMAN", Class: "Mods=unmodified", Probability: 0.95, Expectation: 0.01},
		// two entries of one sequence tied on Probability, the earlier spectrum's Expectation NaN
		{Spectrum: "run.12.12.2", SpectrumFile: "run", Peptide: "NANEXPK", Protein: "sp|P1|A_HUMAN", Class: "Mods=common", Probability: 0.95, Expectation: math.NaN()},
		{Spectrum: "run.13.13.2", SpectrumFile: "run", Peptide: "NANEXPK", Protein: "sp|P1|A_HUMAN", Class: "Mods=unmodified", Probability: 0.95, Expectation: 0.5},
	}

	psms := PSMEvidenceList{
		{Spectrum: "run.1.1.2", SpectrumFile: "run", Peptide: "SHAREDPEPK", Protein: "sp|P1|A_HUMAN", Class: "Mods=rare", Probability: 0.99, PeptideQvalue: 0.001},
		// the last PSM of each sequence is unmodified, a form the sequence was not filed under
		{Spectrum: "run.2.2.2", SpectrumFile: "run", Peptide: "SHAREDPEPK", Protein: "sp|P1|A_HUMAN", Class: "Mods=unmodified", Probability: 0.95, PeptideQvalue: 0.001},
		{Spectrum: "run.3.3.2", SpectrumFile: "run", Peptide: "OXIDIZEDMK", Protein: "sp|P1|A_HUMAN", Class: "Mods=common", Probability: 0.9, PeptideQvalue: 0.002},
		{Spectrum: "run.4.4.2", SpectrumFile: "run", Peptide: "OXIDIZEDMK", Protein: "sp|P1|A_HUMAN", Class: "Mods=unmodified", Probability: 0.85, PeptideQvalue: 0.002},
		{Spectrum: "run.5.5.2", SpectrumFile: "run", Peptide: "NOGROUPK", Protein: "sp|P1|A_HUMAN", Probability: 0.9},
		{Spectrum: "run.6.6.2", SpectrumFile: "run", Peptide: "TIEDK", Protein: "sp|P1|A_HUMAN", Class: "Mods=common", Probability: 0.95},
		{Spectrum: "run.7.7.2", SpectrumFile: "run", Peptide: "TIEDK", Protein: "sp|P1|A_HUMAN", Class: "Mods=unmodified", Probability: 0.95},
		{Spectrum: "run.8.8.2", SpectrumFile: "run", Peptide: "MULTIK", Protein: "sp|P1|A_HUMAN", Class: "Mods=rare", Probability: 0.99},
		{Spectrum: "run.9.9.2", SpectrumFile: "run", Peptide: "MULTIK", Protein: "sp|P1|A_HUMAN", Class: "Mods=unmodified", Probability: 0.90},
		{Spectrum: "run.10.10.2", SpectrumFile: "run", Peptide: "BESTEXPK", Protein: "sp|P1|A_HUMAN", Class: "Mods=common", Probability: 0.95, Expectation: 0.05},
		{Spectrum: "run.11.11.2", SpectrumFile: "run", Peptide: "BESTEXPK", Protein: "sp|P1|A_HUMAN", Class: "Mods=unmodified", Probability: 0.95, Expectation: 0.01},
		{Spectrum: "run.12.12.2", SpectrumFile: "run", Peptide: "NANEXPK", Protein: "sp|P1|A_HUMAN", Class: "Mods=common", Probability: 0.95, Expectation: math.NaN()},
		{Spectrum: "run.13.13.2", SpectrumFile: "run", Peptide: "NANEXPK", Protein: "sp|P1|A_HUMAN", Class: "Mods=unmodified", Probability: 0.95, Expectation: 0.5},
	}

	want := map[string]string{
		"SHAREDPEPK": "Mods=rare",
		"OXIDIZEDMK": "Mods=common",
		"NOGROUPK":   "",
		"MULTIK":     "Mods=rare",
		"TIEDK":      "Mods=common",
		"BESTEXPK":   "Mods=unmodified",
		"NANEXPK":    "Mods=unmodified",
	}

	// the entries as they come, and reversed
	reversed := slices.Clone(pep)
	slices.Reverse(reversed)

	for _, list := range []id.PepIDList{pep, reversed} {
		e := Evidence{PSM: psms}
		e.AssemblePeptideReport(list, "rev_")

		if len(e.Peptides) != len(want) {
			t.Fatalf("%d peptides, want %d", len(e.Peptides), len(want))
		}
		for _, p := range e.Peptides {
			if p.Class != want[p.Sequence] {
				t.Errorf("%s first: %s: Class %q, want %q", list[0].Spectrum, p.Sequence, p.Class, want[p.Sequence])
			}
		}
	}
}

// A peptide.tsv row takes its Probability and Qvalue from the best PSM of the sequence, as it
// always has.
func TestAssemblePeptideReport_StatisticsFromThePSMs(t *testing.T) {

	pep := id.PepIDList{
		{Peptide: "PEPTIDEK", Protein: "sp|P1|A_HUMAN", Probability: 0.9, PeptideQvalue: 0.001},
	}

	var e Evidence
	e.PSM = PSMEvidenceList{
		{Spectrum: "run.1.1.2", SpectrumFile: "run", Peptide: "PEPTIDEK", Protein: "sp|P1|A_HUMAN", Probability: 0.8, PeptideQvalue: 0.001},
		{Spectrum: "run.2.2.2", SpectrumFile: "run", Peptide: "PEPTIDEK", Protein: "sp|P1|A_HUMAN", Probability: 0.85, PeptideQvalue: 0.001},
	}

	e.AssemblePeptideReport(pep, "rev_")

	if len(e.Peptides) != 1 || e.Peptides[0].Probability != 0.85 || e.Peptides[0].Qvalue != 0.001 {
		t.Errorf("peptides %+v, want PEPTIDEK at the best PSM's 0.85 and Qvalue 0.001", e.Peptides)
	}
}
