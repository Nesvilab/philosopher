package fil

import (
	"fmt"
	"sort"
	"testing"

	"github.com/Nesvilab/philosopher/lib/id"
	"github.com/Nesvilab/philosopher/lib/rep"
)

// In sequential filtering, a PSM or an ion is kept only if its peptide passes the peptide FDR.
// The peptide list and the PSM and ion thresholds stay what they were without this gate.
func TestSequentialFDRControl_PeptideGate(t *testing.T) {

	const fdr = 0.05

	var pep id.PepIDList
	add := func(peptide, protein string, charge uint8, prob float64) {
		n := len(pep)
		pep = append(pep, id.PeptideIdentification{
			Spectrum:           fmt.Sprintf("run.%05d.%05d.%d", n, n, charge),
			SpectrumFile:       "run",
			Peptide:            peptide,
			Protein:            protein,
			AssumedCharge:      charge,
			CalcNeutralPepMass: 1000 + float64(len(peptide)),
			Probability:        prob,
		})
	}

	var targetPeptides, decoyPeptides []string
	// 20 target peptides, each seen as 3 ions (charges 2 to 4), with 10 PSMs per peptide
	for i := range 20 {
		peptide := fmt.Sprintf("PEPTIDE%02dK", i)
		targetPeptides = append(targetPeptides, peptide)
		for s := range 10 {
			add(peptide, "sp|P1|A_HUMAN", uint8(2+s%3), 0.99)
		}
	}
	// 3 decoy peptides, one PSM each
	for i := range 3 {
		peptide := fmt.Sprintf("KEDITPEP%02dR", i)
		decoyPeptides = append(decoyPeptides, peptide)
		add(peptide, "rev_sp|P1|A_HUMAN", 2, 0.9)
	}
	// a peptide below the decoys: 3/201 PSMs and 3/61 ions pass a 5% FDR, 3/21 peptides do not.
	// It is the only peptide of protein P2
	add("WEAKPEPK", "sp|P2|B_HUMAN", 2, 0.8)
	// the lowest entry, which the threshold never reaches
	add("KEDITPEPZZR", "rev_sp|P1|A_HUMAN", 2, 0.1)
	decoyPeptides = append(decoyPeptides, "KEDITPEPZZR")

	pro := id.ProtIDList{
		{ProteinName: "sp|P1|A_HUMAN", UniqueStrippedPeptides: targetPeptides},
		{ProteinName: "sp|P2|B_HUMAN", UniqueStrippedPeptides: []string{"WEAKPEPK"}},
		{ProteinName: "rev_sp|P1|A_HUMAN", UniqueStrippedPeptides: decoyPeptides},
	}

	// the lists without the gate, filtered the way sequentialFDRControl filters them
	reference := make(id.PepIDList, len(pep))
	copy(reference, pep)
	extPep := extractPSMfromPepXML("sequential", reference, pro)
	sort.Sort(extPep)
	wantPSM, _ := PepXMLFDRFilter(GetUniquePSMs(extPep), fdr, "PSM", "rev_", "", 0)
	wantPep, _ := PepXMLFDRFilter(GetUniquePeptides(extPep), fdr, "Peptide", "rev_", "", 0)
	wantIon, _ := PepXMLFDRFilter(getUniquePeptideIons(extPep), fdr, "Ion", "rev_", "", 0)

	keys := func(list id.PepIDListPtrs) map[string]bool {
		m := make(map[string]bool)
		for _, i := range list {
			m[fmt.Sprintf("%s#%s#%d", i.Spectrum, i.Peptide, i.AssumedCharge)] = true
		}
		return m
	}
	peptides := func(list id.PepIDListPtrs) map[string]bool {
		m := make(map[string]bool)
		for _, i := range list {
			m[i.Peptide] = true
		}
		return m
	}

	// the scenario the gate is for: WEAKPEPK passes the PSM and ion FDR, not the peptide FDR
	if !peptides(wantPSM)["WEAKPEPK"] || !peptides(wantIon)["WEAKPEPK"] || peptides(wantPep)["WEAKPEPK"] {
		t.Fatalf("WEAKPEPK in PSMs %v, ions %v, peptides %v; want true, true, false",
			peptides(wantPSM)["WEAKPEPK"], peptides(wantIon)["WEAKPEPK"], peptides(wantPep)["WEAKPEPK"])
	}

	ungrouped := groupThresholds{
		psm:     map[string]float64{"": 0},
		peptide: map[string]float64{"": 0},
		ion:     map[string]float64{"": 0},
	}
	sequentialFDRControl(pep, pro, fdr, fdr, fdr, ungrouped, false, "rev_")

	var gotPSM, gotPep, gotIon id.PepIDList
	gotPSM.Restore("psm")
	gotPep.Restore("pep")
	gotIon.Restore("ion")
	ptrs := func(list id.PepIDList) id.PepIDListPtrs {
		p := make(id.PepIDListPtrs, len(list))
		for i := range list {
			p[i] = &list[i]
		}
		return p
	}

	// the peptide list is the one without the gate
	if got, want := keys(ptrs(gotPep)), keys(wantPep); fmt.Sprint(got) != fmt.Sprint(want) {
		t.Errorf("peptides %v, want %v", got, want)
	}

	// the PSMs and the ions are the ones without the gate, less those of failing peptides
	passed := peptides(wantPep)
	for _, level := range []struct {
		name string
		got  id.PepIDListPtrs
		want id.PepIDListPtrs
	}{{"PSM", ptrs(gotPSM), wantPSM}, {"ion", ptrs(gotIon), wantIon}} {
		want := make(map[string]bool)
		removed := 0
		for _, i := range level.want {
			if passed[i.Peptide] {
				want[fmt.Sprintf("%s#%s#%d", i.Spectrum, i.Peptide, i.AssumedCharge)] = true
			} else {
				removed++
			}
		}
		if removed == 0 {
			t.Errorf("%s: the gate removed nothing, want WEAKPEPK removed", level.name)
		}
		if got := keys(level.got); fmt.Sprint(got) != fmt.Sprint(want) {
			t.Errorf("%s: kept %v, want %v", level.name, got, want)
		}
		if peptides(level.got)["WEAKPEPK"] {
			t.Errorf("%s: WEAKPEPK kept", level.name)
		}
	}

	// protein.tsv follows psm.tsv, as it does without the gate: the spectral counts are those of
	// the gated PSMs, and a protein left with no PSM, here P2, is not reported
	proteinReport := func(list id.PepIDList) map[string]int {
		var e rep.Evidence
		e.AssemblePSMReport(list, "rev_")
		e.Proteins = rep.ProteinEvidenceList{{PartHeader: "sp|P1|A_HUMAN"}, {PartHeader: "sp|P2|B_HUMAN"}}
		e.SyncPSMToProteins("rev_")
		e = e.RemoveNonRazorProteinsNotPresentInPsms("rev_")
		spc := make(map[string]int)
		for _, p := range e.Proteins {
			spc[p.PartHeader] = p.TotalSpC
		}
		return spc
	}
	ungated := make(id.PepIDList, len(wantPSM))
	for i := range wantPSM {
		ungated[i] = *wantPSM[i]
	}
	if got, want := fmt.Sprint(proteinReport(ungated)), fmt.Sprint(map[string]int{"sp|P1|A_HUMAN": 200, "sp|P2|B_HUMAN": 1}); got != want {
		t.Errorf("proteins without the gate %s, want %s", got, want)
	}
	if got, want := fmt.Sprint(proteinReport(gotPSM)), fmt.Sprint(map[string]int{"sp|P1|A_HUMAN": 200}); got != want {
		t.Errorf("proteins with the gate %s, want %s", got, want)
	}
}
