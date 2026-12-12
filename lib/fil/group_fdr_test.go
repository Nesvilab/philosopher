package fil

import (
	"bytes"
	"fmt"
	"os"
	"path/filepath"
	"sort"
	"strings"
	"testing"

	"github.com/Nesvilab/philosopher/lib/id"
	"github.com/Nesvilab/philosopher/lib/rep"
	"github.com/Nesvilab/philosopher/lib/sys"

	"github.com/sirupsen/logrus"
)

// groupFDRPSMs builds PSMs for the group FDR tests, one spectrum each.
type groupFDRPSMs struct {
	list id.PepIDList
}

func (g *groupFDRPSMs) add(peptide, protein, class string, charge uint8, mass, prob float64) {
	n := len(g.list)
	g.list = append(g.list, id.PeptideIdentification{
		Spectrum:           fmt.Sprintf("run.%05d.%05d.%d", n, n, charge),
		SpectrumFile:       "run",
		Peptide:            peptide,
		Protein:            protein,
		AssumedCharge:      charge,
		CalcNeutralPepMass: mass,
		Probability:        prob,
		Class:              class,
	})
}

func (g *groupFDRPSMs) ptrs() id.PepIDListPtrs {
	p := make(id.PepIDListPtrs, len(g.list))
	for i := range g.list {
		p[i] = &g.list[i]
	}
	return p
}

// proteins gives every protein of the PSMs with its peptides, so that the sequential filter
// keeps every PSM, as it does under --prot 1
func (g *groupFDRPSMs) proteins() id.ProtIDList {
	peptides := make(map[string]map[string]bool)
	for _, i := range g.list {
		if peptides[i.Protein] == nil {
			peptides[i.Protein] = make(map[string]bool)
		}
		peptides[i.Protein][i.Peptide] = true
	}
	var pro id.ProtIDList
	for protein, set := range peptides {
		p := id.ProteinIdentification{ProteinName: protein}
		for peptide := range set {
			p.UniqueStrippedPeptides = append(p.UniqueStrippedPeptides, peptide)
		}
		sort.Strings(p.UniqueStrippedPeptides)
		pro = append(pro, p)
	}
	sort.Slice(pro, func(i, j int) bool { return pro[i].ProteinName < pro[j].ProteinName })
	return pro
}

func entryKeys(list id.PepIDList) []string {
	keys := make([]string, 0, len(list))
	for _, i := range list {
		keys = append(keys, fmt.Sprintf("%s|%s|%s|%d", i.Spectrum, i.Peptide, i.Class, i.AssumedCharge))
	}
	sort.Strings(keys)
	return keys
}

func ptrKeys(list id.PepIDListPtrs) []string {
	values := make(id.PepIDList, len(list))
	for i := range list {
		values[i] = *list[i]
	}
	return entryKeys(values)
}

func restored(level string) id.PepIDList {
	var list id.PepIDList
	list.Restore(level)
	return list
}

func inWorkspace(t *testing.T) {
	t.Chdir(t.TempDir())
	if err := os.Mkdir(sys.MetaDir(), sys.FilePermission()); err != nil {
		t.Fatal(err)
	}
}

// A group whose FDR never exceeds the target keeps every entry, the lowest one included. The
// loop that looked for the threshold stopped one entry short of the end of the list, so the
// lowest entry of such a group was always lost.
func TestPepXMLFDRFilter_KeepsTheLastEntry(t *testing.T) {

	input := make(map[string]id.PepIDListPtrs)
	for i := range 5 {
		spectrum := fmt.Sprintf("run.%05d.%05d.2", i, i)
		input[spectrum] = id.PepIDListPtrs{{
			Spectrum: spectrum, SpectrumFile: "run", Peptide: fmt.Sprintf("PEPTIDE%dK", i),
			Protein: "sp|P1|A_HUMAN", AssumedCharge: 2, Probability: 0.99 - float64(i)*0.1,
		}}
	}

	filtered, threshold := PepXMLFDRFilter(input, 0.01, "PSM", "rev_", "")
	if len(filtered) != 5 {
		t.Errorf("kept %d of 5 targets with no decoy, want all of them", len(filtered))
	}
	if want := 0.99 - 4*0.1; threshold != want {
		t.Errorf("threshold %g, want %g, the lowest entry", threshold, want)
	}

	// the second pass of the sequential filter: its list ends at the threshold of the first,
	// which is its lower bound, and the entry sitting on it stays
	filtered, threshold = PepXMLFDRFilter(input, 0.01, "PSM", "rev_", "", 0.99-4*0.1)
	if len(filtered) != 5 || threshold != 0.99-4*0.1 {
		t.Errorf("bounded pass kept %d at %g, want 5 at %g", len(filtered), threshold, 0.99-4*0.1)
	}

	// a lone entry is a list whose last entry is its first
	single := map[string]id.PepIDListPtrs{"run.1.1.2": {{Spectrum: "run.1.1.2", SpectrumFile: "run", Peptide: "PEPTIDEK", Protein: "sp|P1|A_HUMAN", Probability: 0.9}}}
	if filtered, _ := PepXMLFDRFilter(single, 0.01, "PSM", "rev_", ""); len(filtered) != 1 {
		t.Errorf("a single target was not kept")
	}
}

// The thin-group warnings are for the first pass. The bounded second pass filters what the
// first one kept, so a group there holding no decoy is expected, and saying its FDR cannot be
// estimated, before keeping fewer entries than the warning said it would, misled.
func TestFilterByGroup_WarnsOnlyInTheFirstPass(t *testing.T) {

	input := make(map[string]id.PepIDListPtrs)
	groupPSMs(input, "Mods=rare", "sp|P1|A_HUMAN", 0.95, 20)

	logged := func(bounds map[string]float64) string {
		var buf bytes.Buffer
		out := logrus.StandardLogger().Out
		logrus.SetOutput(&buf)
		defer logrus.SetOutput(out)
		filterByGroup(input, 0.01, "PSM", "rev_", bounds)
		return buf.String()
	}

	if got := logged(nil); !strings.Contains(got, "holds no decoy") {
		t.Errorf("first pass did not warn about a group with no decoy: %s", got)
	}
	if got := logged(map[string]float64{"Mods=rare": 0.95}); strings.Contains(got, "level=warning") {
		t.Errorf("bounded pass warned: %s", got)
	}
}

// The peptide FDR scores a sequence in the group of its best PSM only. A sequence that fails
// there is lost with every form of it, though another form may, on its own, clear the PSM and
// the peptide thresholds of its own group; the warning names those sequences, and only those.
func TestWarnFailedInBestGroup(t *testing.T) {

	var g groupFDRPSMs
	// fails in the rare group; its unmodified form clears both unmodified thresholds
	g.add("LOSTK", "sp|P1|A_HUMAN", "Mods=rare", 2, 1080, 0.95)
	g.add("LOSTK", "sp|P1|A_HUMAN", "Mods=unmodified", 2, 1000, 0.90)
	// its unmodified form clears the PSM threshold, not the peptide one
	g.add("WEAKK", "sp|P1|A_HUMAN", "Mods=rare", 2, 1080, 0.95)
	g.add("WEAKK", "sp|P1|A_HUMAN", "Mods=unmodified", 2, 1000, 0.84)
	// passed: nothing was lost
	g.add("PASSEDK", "sp|P1|A_HUMAN", "Mods=rare", 2, 1080, 0.99)
	g.add("PASSEDK", "sp|P1|A_HUMAN", "Mods=unmodified", 2, 1000, 0.90)
	// a decoy is no identification to lose
	g.add("KTSOL", "rev_sp|P1|A_HUMAN", "Mods=rare", 2, 1080, 0.95)
	g.add("KTSOL", "rev_sp|P1|A_HUMAN", "Mods=unmodified", 2, 1000, 0.90)
	// its other form is in a group no sequence was filed under, which has no peptide threshold
	g.add("UNJUDGEDK", "sp|P1|A_HUMAN", "Mods=rare", 2, 1080, 0.95)
	g.add("UNJUDGEDK", "sp|P1|A_HUMAN", "Mods=common", 2, 1016, 0.90)
	// no other form
	g.add("ONLYRAREK", "sp|P1|A_HUMAN", "Mods=rare", 2, 1080, 0.95)

	peptides := GetUniquePeptides(g.ptrs())
	passed := id.PepIDListPtrs{peptides["PASSEDK"][0]}
	thresholds := groupThresholds{
		psm:     map[string]float64{"Mods=unmodified": 0.80, "Mods=common": 0.5, "Mods=rare": 0.97},
		peptide: map[string]float64{"Mods=unmodified": 0.85, "Mods=rare": 0.97},
	}

	var buf bytes.Buffer
	out := logrus.StandardLogger().Out
	logrus.SetOutput(&buf)
	defer logrus.SetOutput(out)

	if n := warnFailedInBestGroup(peptides, passed, thresholds, "rev_"); n != 1 {
		t.Errorf("reported %d sequences, want 1, LOSTK", n)
	}
	logged := buf.String()
	if !strings.Contains(logged, "rejected 1 sequences") || !strings.Contains(logged, "LOSTK") {
		t.Errorf("warning does not name LOSTK: %s", logged)
	}
	for _, other := range []string{"WEAKK", "PASSEDK", "KTSOL", "UNJUDGEDK", "ONLYRAREK"} {
		if strings.Contains(logged, other) {
			t.Errorf("warning names %s: %s", other, logged)
		}
	}

	// the first pass runs it on the peptides it filtered: LOSTK is filed under the rare group on
	// its best PSM and fails there, below three decoys, while its unmodified form clears the
	// thresholds of the unmodified group
	inWorkspace(t)
	var h groupFDRPSMs
	for i := range 40 {
		h.add(fmt.Sprintf("UNMOD%02dK", i), "sp|P1|A_HUMAN", "Mods=unmodified", 2, 1000, 0.99)
	}
	for i := range 10 {
		h.add(fmt.Sprintf("TAIL%02dK", i), "sp|P1|A_HUMAN", "Mods=unmodified", 2, 1000, 0.9)
	}
	for i := range 20 {
		for s := range 10 {
			h.add(fmt.Sprintf("RARE%02dK", i), "sp|P1|A_HUMAN", "Mods=rare", uint8(2+s%3), 1080, 0.99)
		}
	}
	for i := range 3 {
		h.add(fmt.Sprintf("KEDIT%02dR", i), "rev_sp|P1|A_HUMAN", "Mods=rare", 2, 1080, 0.97)
	}
	h.add("LOSTK", "sp|P1|A_HUMAN", "Mods=rare", 2, 1080, 0.96)
	h.add("LOSTK", "sp|P1|A_HUMAN", "Mods=unmodified", 2, 1000, 0.95)

	buf.Reset()
	processPeptideIdentifications(h.ptrs(), "rev_", 0.05, 0.05, 0.05, true, filepath.Join(t.TempDir(), PeptideTargetDecoyFile))
	for _, i := range restored("pep") {
		if i.Peptide == "LOSTK" {
			t.Fatalf("scenario not built: LOSTK passed the peptide FDR in %s", i.Class)
		}
	}
	if logged := buf.String(); !strings.Contains(logged, "rejected 1 sequences") || !strings.Contains(logged, "LOSTK") {
		t.Errorf("the first pass did not warn about LOSTK: %s", logged)
	}
}

// The PSM a peptide or an ion is scored on, and so its group, does not depend on the order
// the PSMs came in: the two passes of the sequential filter build their lists in different
// orders, and a peptide whose best PSMs tie across groups changed group between them.
func TestRepresentativeIndependentOfInputOrder(t *testing.T) {

	a := &id.PeptideIdentification{Spectrum: "run.2.2.2", SpectrumFile: "run", Peptide: "TIEDPEPK", AssumedCharge: 2, CalcNeutralPepMass: 1000, Probability: 0.9997, Class: "Mods=unmodified"}
	b := &id.PeptideIdentification{Spectrum: "run.1.1.2", SpectrumFile: "run", Peptide: "TIEDPEPK", AssumedCharge: 2, CalcNeutralPepMass: 1000, Probability: 0.9997, Class: "Mods=common"}

	for _, order := range []id.PepIDListPtrs{{a, b}, {b, a}} {
		peptides := GetUniquePeptides(order)
		if got := peptides["TIEDPEPK"][0]; got != b {
			t.Errorf("peptide scored on %s, want %s, the first spectrum of the tie", got.Spectrum, b.Spectrum)
		}
		for _, ion := range ExtractIonsFromPSMs(order) {
			if ion[0] != b {
				t.Errorf("ion scored on %s, want %s", ion[0].Spectrum, b.Spectrum)
			}
		}
	}
}

// With group FDR a sequence is scored at the peptide level on its best PSM, in the group of that
// PSM. Once it passes, every form of it passes the peptide level: SHAREDPEPK passes unmodified,
// and its phosphorylated form, which passes the PSM and the ion FDR of the rare group but would
// not pass its peptide FDR on its own, is kept. RAREONLYK, seen phosphorylated only, is scored in
// the rare group, fails its peptide FDR there, and the gate removes its PSM and its ion.
func TestSequentialFDRControl_GateKeepsEveryFormOfAPassingSequence(t *testing.T) {

	inWorkspace(t)

	const fdr = 0.05
	var g groupFDRPSMs

	// unmodified group: 20 peptides with a PSM each, SHAREDPEPK the best of them
	g.add("SHAREDPEPK", "sp|P1|A_HUMAN", "Mods=unmodified", 2, 1000, 0.995)
	for i := range 20 {
		g.add(fmt.Sprintf("UNMOD%02dK", i), "sp|P1|A_HUMAN", "Mods=unmodified", 2, 1000, 0.99)
	}

	// rare group: 20 peptides with 10 PSMs each over charges 2 to 4, three decoys below them, and
	// two phosphorylated PSMs below the decoys. At 5% both pass the PSM FDR (3/202) and the ion
	// FDR (3/62); RAREONLYK, the only one scored in the rare group, fails its peptide FDR (3/21)
	for i := range 20 {
		for s := range 10 {
			g.add(fmt.Sprintf("RARE%02dK", i), "sp|P1|A_HUMAN", "Mods=rare", uint8(2+s%3), 1080, 0.99)
		}
	}
	for i := range 3 {
		g.add(fmt.Sprintf("KEDIT%02dR", i), "rev_sp|P1|A_HUMAN", "Mods=rare", 2, 1080, 0.9)
	}
	g.add("SHAREDPEPK", "sp|P1|A_HUMAN", "Mods=rare", 2, 1080, 0.8)
	g.add("RAREONLYK", "sp|P1|A_HUMAN", "Mods=rare", 2, 1080, 0.8)

	first := processPeptideIdentifications(g.ptrs(), "rev_", fdr, fdr, fdr, true, filepath.Join(t.TempDir(), PeptideTargetDecoyFile))

	has := func(list id.PepIDList, peptide, class string) bool {
		for _, i := range list {
			if i.Peptide == peptide && (class == "" || i.Class == class) {
				return true
			}
		}
		return false
	}

	firstPSM, firstIon, firstPep := restored("psm"), restored("ion"), restored("pep")
	for _, peptide := range []string{"SHAREDPEPK", "RAREONLYK"} {
		if !has(firstPSM, peptide, "Mods=rare") || !has(firstIon, peptide, "Mods=rare") {
			t.Fatalf("scenario not built: the phosphorylated %s must pass the PSM and the ion FDR", peptide)
		}
	}
	if !has(firstPep, "SHAREDPEPK", "Mods=unmodified") || has(firstPep, "SHAREDPEPK", "Mods=rare") || has(firstPep, "RAREONLYK", "") {
		t.Fatalf("scenario not built: SHAREDPEPK must pass the peptide FDR unmodified, RAREONLYK fail it: %v", entryKeys(firstPep))
	}

	sequentialFDRControl(firstPSM, g.proteins(), fdr, fdr, fdr, first, true, "rev_")

	psms, ions, peptides := restored("psm"), restored("ion"), restored("pep")
	if !has(psms, "SHAREDPEPK", "Mods=rare") || !has(ions, "SHAREDPEPK", "Mods=rare") {
		t.Errorf("the phosphorylated SHAREDPEPK was removed, though its sequence passed the peptide FDR unmodified")
	}
	if !has(psms, "SHAREDPEPK", "Mods=unmodified") || !has(ions, "SHAREDPEPK", "Mods=unmodified") || !has(peptides, "SHAREDPEPK", "Mods=unmodified") {
		t.Errorf("the unmodified SHAREDPEPK was removed")
	}
	if has(psms, "RAREONLYK", "") || has(ions, "RAREONLYK", "") || has(peptides, "RAREONLYK", "") {
		t.Errorf("RAREONLYK was kept, though it failed the peptide FDR of the rare group")
	}
}

// Under --prot 1 the protein filter keeps every protein, and the second pass of the sequential
// filter has to come back with what the first one kept, group by group and level by level,
// less the PSMs and the ions of peptides that failed. It did not: it lost the lowest entry of
// every group sitting on its threshold. (A peptide or an ion whose best PSMs tie across groups
// could also change group between the passes; TestRepresentativeIndependentOfInputOrder covers
// that, as a tie here only shows when the two passes happen to order it differently.)
func TestSequentialFDRControl_UnderProt1ReproducesTheFirstPass(t *testing.T) {

	inWorkspace(t)

	const fdr = 0.05
	var g groupFDRPSMs

	// unmodified: 40 peptides with two PSMs each, one decoy, and a tail the FDR keeps down to
	// its last entry
	for i := range 40 {
		g.add(fmt.Sprintf("UNMOD%02dK", i), "sp|P1|A_HUMAN", "Mods=unmodified", 2, 1000, 0.99)
		g.add(fmt.Sprintf("UNMOD%02dK", i), "sp|P1|A_HUMAN", "Mods=unmodified", 3, 1000, 0.97)
	}
	g.add("KEDITUR", "rev_sp|P1|A_HUMAN", "Mods=unmodified", 2, 1000, 0.7)
	for i := range 5 {
		g.add(fmt.Sprintf("TAIL%02dK", i), "sp|P2|B_HUMAN", "Mods=unmodified", 2, 1000, 0.6-float64(i)*0.01)
	}

	// common: the oxidized forms of ten of them, two tied with their unmodified PSM
	for i := range 10 {
		prob := 0.95
		if i < 2 {
			prob = 0.99
		}
		g.add(fmt.Sprintf("UNMOD%02dK", i), "sp|P1|A_HUMAN", "Mods=common", 2, 1016, prob)
	}

	// an ion two groups share, tied: the same sequence, charge and mass, labelled unmodified on
	// one spectrum and common on another
	g.add("TIEDIONK", "sp|P1|A_HUMAN", "Mods=unmodified", 2, 1000, 0.99)
	g.add("TIEDIONK", "sp|P1|A_HUMAN", "Mods=common", 2, 1000, 0.99)

	// rare: a group with no decoy, kept down to its last entry
	for i := range 6 {
		g.add(fmt.Sprintf("UNMOD%02dK", i), "sp|P1|A_HUMAN", "Mods=rare", 2, 1080, 0.98-float64(i)*0.05)
	}

	first := processPeptideIdentifications(g.ptrs(), "rev_", fdr, fdr, fdr, true, filepath.Join(t.TempDir(), PeptideTargetDecoyFile))
	firstPSM, firstPep, firstIon := restored("psm"), restored("pep"), restored("ion")

	toPtrs := func(list id.PepIDList) id.PepIDListPtrs {
		p := make(id.PepIDListPtrs, len(list))
		for i := range list {
			p[i] = &list[i]
		}
		return p
	}
	wantPSM, wantIon := gateByPeptides(toPtrs(firstPSM), toPtrs(firstIon), toPtrs(firstPep))

	sequentialFDRControl(firstPSM, g.proteins(), fdr, fdr, fdr, first, true, "rev_")
	secondPSM, secondPep, secondIon := restored("psm"), restored("pep"), restored("ion")

	for _, level := range []struct {
		name      string
		got, want []string
	}{
		{"PSM", entryKeys(secondPSM), ptrKeys(wantPSM)},
		{"peptide", entryKeys(secondPep), entryKeys(firstPep)},
		{"ion", entryKeys(secondIon), ptrKeys(wantIon)},
	} {
		if strings.Join(level.got, "\n") != strings.Join(level.want, "\n") {
			t.Errorf("%s level: second pass kept\n%v\nfirst pass kept\n%v", level.name, level.got, level.want)
		}
	}

	// every group here stays within 5% down to its last entry, at every level, so the two
	// passes keep every PSM, the decoy above the unmodified tail included
	if n := len(secondPSM); n != len(g.list) {
		t.Errorf("%d PSMs kept, want all %d", n, len(g.list))
	}
}

// A peptide that maps to a target protein takes its Protein Evidence from its target proteins
// only. A decoy protein it also maps to carries the PE of the target it was reversed from,
// which says nothing about the peptide: a peptide found only in a PE=2 target was filed under
// PE=1 because some reversed PE=1 protein holds the same sequence.
func TestAssignProteinEvidence_TargetProteinsOnly(t *testing.T) {

	pe := map[string]int32{
		"sp|P1|ONE":           1,
		"nuORF_P2":            2,
		"rev_sp|P1|ONE":       1,
		"rev_nuORF_P2":        2,
		"rev_sp|P9|CONTAM_PE": 1,
	}

	psms := id.PepIDListPtrs{
		// a nuORF peptide that a reversed PE=1 contaminant also holds stays PE=2
		{Peptide: "VLPVPAG", Protein: "nuORF_P2", AlternativeProteins: map[string]string{"rev_nuORF_P2": "", "rev_sp|P9|CONTAM_PE": ""}},
		// the decoy may come first, as the search hit, before its promotion to a target
		{Peptide: "AAAAALGLR", Protein: "rev_sp|P1|ONE", AlternativeProteins: map[string]string{"nuORF_P2": ""}},
		// a target and a decoy protein of PE=1 and PE=2: the target's PE
		{Peptide: "CCCCK", Protein: "sp|P1|ONE", AlternativeProteins: map[string]string{"rev_nuORF_P2": ""}},
		// a decoy-only peptide reads its decoy proteins
		{Peptide: "DDDDK", Protein: "rev_nuORF_P2", AlternativeProteins: map[string]string{"rev_sp|P1|ONE": ""}},
		// a target with no PE= stays without one, whatever its decoy carries
		{Peptide: "EEEEK", Protein: "sp|P8|NOPE", AlternativeProteins: map[string]string{"rev_sp|P1|ONE": ""}},
	}

	AssignProteinEvidence(psms, pe, "rev_")

	want := []int32{2, 2, 1, 1, id.NoProteinEvidence}
	for i := range psms {
		if psms[i].ProteinEvidence != want[i] {
			t.Errorf("%s: ProteinEvidence = %d, want %d", psms[i].Peptide, psms[i].ProteinEvidence, want[i])
		}
	}

	// without a decoy tag there is no telling a decoy apart, and every protein counts
	noTag := id.PepIDListPtrs{{Peptide: "VLPVPAG", Protein: "nuORF_P2", AlternativeProteins: map[string]string{"rev_sp|P9|CONTAM_PE": ""}}}
	AssignProteinEvidence(noTag, pe, "")
	if noTag[0].ProteinEvidence != 1 {
		t.Errorf("without a decoy tag: ProteinEvidence = %d, want 1", noTag[0].ProteinEvidence)
	}
}

// Each mode of the filter reports a sequence under the group of its best PSM, the group the
// peptide FDR filed it under, with a Probability and a Qvalue that passed. SHAREDPEPK is best
// unmodified and also seen phosphorylated, PHOSBESTK the other way round; peptide.tsv used to take
// the Class of whichever PSM of the sequence it read last.
func TestGroupedPeptideReport_ClassOfTheBestPSM(t *testing.T) {

	const fdr = 0.05

	build := func() *groupFDRPSMs {
		var g groupFDRPSMs
		// unmodified: 20 peptides, SHAREDPEPK the best, no decoy
		g.add("SHAREDPEPK", "sp|P1|A_HUMAN", "Mods=unmodified", 2, 1000, 0.995)
		for i := range 20 {
			g.add(fmt.Sprintf("UNMOD%02dK", i), "sp|P1|A_HUMAN", "Mods=unmodified", 2, 1000, 0.99)
		}
		g.add("PHOSBESTK", "sp|P1|A_HUMAN", "Mods=unmodified", 2, 1000, 0.97)
		// rare: 20 peptides with 10 PSMs each and 3 decoys; PHOSBESTK at the top, SHAREDPEPK
		// below the decoys, where it passes the PSM FDR (3/202)
		g.add("PHOSBESTK", "sp|P1|A_HUMAN", "Mods=rare", 2, 1080, 0.996)
		for i := range 20 {
			for s := range 10 {
				g.add(fmt.Sprintf("RARE%02dK", i), "sp|P1|A_HUMAN", "Mods=rare", uint8(2+s%3), 1080, 0.99)
			}
		}
		for i := range 3 {
			g.add(fmt.Sprintf("KEDIT%02dR", i), "rev_sp|P1|A_HUMAN", "Mods=rare", 2, 1080, 0.9)
		}
		g.add("SHAREDPEPK", "sp|P1|A_HUMAN", "Mods=rare", 2, 1080, 0.8)
		return &g
	}

	modes := []struct {
		name   string
		second func(g *groupFDRPSMs, first groupThresholds)
	}{
		{"first pass only", func(*groupFDRPSMs, groupThresholds) {}},
		{"2D", func(g *groupFDRPSMs, _ groupThresholds) {
			var targets id.ProtIDList
			for _, p := range g.proteins() {
				if !strings.HasPrefix(p.ProteinName, "rev_") {
					targets = append(targets, p)
				}
			}
			twoDFDRFilter(g.list, targets, fdr, fdr, fdr, true, "rev_")
		}},
		{"sequential", func(g *groupFDRPSMs, first groupThresholds) {
			sequentialFDRControl(restored("psm"), g.proteins(), fdr, fdr, fdr, first, true, "rev_")
		}},
	}

	want := map[string]struct {
		class       string
		probability float64
	}{
		"SHAREDPEPK": {"Mods=unmodified", 0.995},
		"PHOSBESTK":  {"Mods=rare", 0.996},
	}

	for _, mode := range modes {
		t.Run(mode.name, func(t *testing.T) {

			inWorkspace(t)
			g := build()
			first := processPeptideIdentifications(g.ptrs(), "rev_", fdr, fdr, fdr, true, filepath.Join(t.TempDir(), PeptideTargetDecoyFile))
			mode.second(g, first)

			e := rep.New()
			e.AssemblePSMReport(restored("psm"), "rev_")
			e.AssemblePeptideReport(restored("pep"), "rev_")

			found := 0
			for _, p := range e.Peptides {
				w, ok := want[p.Sequence]
				if !ok {
					continue
				}
				found++
				if p.Class != w.class || p.Probability != w.probability || p.Qvalue > fdr {
					t.Errorf("%s: Class %q, Probability %g, Qvalue %g; want %q, %g and a Qvalue within %g", p.Sequence, p.Class, p.Probability, p.Qvalue, w.class, w.probability, fdr)
				}
			}
			if found != len(want) {
				t.Errorf("%d of SHAREDPEPK and PHOSBESTK have a peptide.tsv row, want both", found)
			}
		})
	}
}
