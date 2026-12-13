package fil

import (
	"fmt"
	"os"
	"testing"

	"github.com/Nesvilab/philosopher/lib/id"
	"github.com/Nesvilab/philosopher/lib/raz"
	"github.com/Nesvilab/philosopher/lib/sys"
)

// listed is how RazorFilter enters a protein named only as indistinguishable from another or as a
// parent of the peptide: with no weight of its own
var listed = raz.MappedProtein{W: -1, GW: -1, TNP: -1, SID: "zzz"}

func TestRazorProtein(t *testing.T) {

	tests := []struct {
		name   string
		mapped map[string]raz.MappedProtein
		want   string
	}{
		{
			// VKPKAAKPK of the HLA phospho data: the three histones tie on group weight, two of
			// them on peptides as well, and the decoy holds the peptide with no weight. The decoy
			// used to win on 'a#rev_...' sorting first, and the reports dropped the peptide.
			name: "a decoy with no weight does not win on its name",
			mapped: map[string]raz.MappedProtein{
				"sp|P16401|H15_HUMAN":     {W: 0.33, GW: 0.33, TNP: 2, SID: "a"},
				"sp|P16403|H12_HUMAN":     {W: 0.33, GW: 0.33, TNP: 1, SID: "a"},
				"sp|P10412|H14_HUMAN":     {W: 0.33, GW: 0.33, TNP: 2, SID: "a"},
				"rev_sp|P16403|H12_HUMAN": {W: 0, GW: 0, TNP: 0, SID: "a"},
			},
			want: "sp|P10412|H14_HUMAN",
		},
		{
			// YELPDGQVI of the custom database: the protein with the most peptides held the
			// peptide with a lower group weight, and used to win on its peptides
			name: "peptides count only among the proteins tied on group weight",
			mapped: map[string]raz.MappedProtein{
				"sp|P1|A_HUMAN": {W: 0.33, GW: 0.33, TNP: 3, SID: "a"},
				"sp|P2|B_HUMAN": {W: 0.33, GW: 0.33, TNP: 1, SID: "a"},
				"sp|P3|C_HUMAN": {W: 0.32, GW: 0.32, TNP: 49, SID: "a"},
			},
			want: "sp|P1|A_HUMAN",
		},
		{
			// the ubiquitin peptides of the HLA phospho data went to UBB, which holds them with
			// no weight, over RS27A and RL40
			name: "the name counts only among the proteins tied on group weight and peptides",
			mapped: map[string]raz.MappedProtein{
				"sp|P62979|RS27A_HUMAN": {W: 0.5, GW: 0.5, TNP: 2, SID: "a"},
				"sp|P62987|RL40_HUMAN":  {W: 0.5, GW: 0.5, TNP: 2, SID: "a"},
				"sp|P0CG47|UBB_HUMAN":   {W: 0, GW: 0, TNP: 0, SID: "a"},
			},
			want: "sp|P62979|RS27A_HUMAN",
		},
		{
			name: "a target before a decoy tied with it on group weight and peptides",
			mapped: map[string]raz.MappedProtein{
				"sp|P1|A_HUMAN":     {W: 0.5, GW: 0.5, TNP: 2, SID: "b"},
				"rev_sp|P2|B_HUMAN": {W: 0.5, GW: 0.5, TNP: 2, SID: "a"},
			},
			want: "sp|P1|A_HUMAN",
		},
		{
			name: "a decoy with the highest group weight keeps the peptide",
			mapped: map[string]raz.MappedProtein{
				"sp|P1|A_HUMAN":     {W: 0.4, GW: 0.4, TNP: 5, SID: "a"},
				"rev_sp|P2|B_HUMAN": {W: 0.45, GW: 0.45, TNP: 1, SID: "a"},
			},
			want: "rev_sp|P2|B_HUMAN",
		},
		{
			name: "a target before a decoy tied with it on group weight, whatever their peptides",
			mapped: map[string]raz.MappedProtein{
				"sp|P1|A_HUMAN":     {W: 0.4, GW: 0.4, TNP: 1, SID: "a"},
				"rev_sp|P2|B_HUMAN": {W: 0.4, GW: 0.4, TNP: 2, SID: "a"},
			},
			want: "sp|P1|A_HUMAN",
		},
		{
			// before razorProtein, C won on its peptides over all three; settling the peptides
			// among the two tied on group weight alone would hand the peptide to the decoy
			name: "a decoy tied on group weight does not take a target's peptide on its peptides",
			mapped: map[string]raz.MappedProtein{
				"sp|P1|A_HUMAN":     {W: 0.4, GW: 0.4, TNP: 1, SID: "a"},
				"rev_sp|P2|B_HUMAN": {W: 0.4, GW: 0.4, TNP: 2, SID: "a"},
				"sp|P3|C_HUMAN":     {W: 0.2, GW: 0.2, TNP: 5, SID: "a"},
			},
			want: "sp|P1|A_HUMAN",
		},
		{
			name: "peptides count among the targets tied on group weight",
			mapped: map[string]raz.MappedProtein{
				"sp|P1|A_HUMAN":     {W: 0.4, GW: 0.4, TNP: 1, SID: "a"},
				"sp|P2|B_HUMAN":     {W: 0.4, GW: 0.4, TNP: 3, SID: "b"},
				"rev_sp|P3|C_HUMAN": {W: 0.4, GW: 0.4, TNP: 9, SID: "a"},
			},
			want: "sp|P2|B_HUMAN",
		},
		{
			// the decoy tag marks a decoy only at the start of its name
			name: "a target whose name holds the decoy tag is a target",
			mapped: map[string]raz.MappedProtein{
				"sp|P1|rev_A_HUMAN": {W: 0.4, GW: 0.4, TNP: 2, SID: "b"},
				"sp|P2|B_HUMAN":     {W: 0.4, GW: 0.4, TNP: 1, SID: "a"},
			},
			want: "sp|P1|rev_A_HUMAN",
		},
		{
			name: "group sibling ID before name",
			mapped: map[string]raz.MappedProtein{
				"sp|P1|A_HUMAN": {W: 0.4, GW: 0.4, TNP: 1, SID: "b"},
				"sp|P2|B_HUMAN": {W: 0.4, GW: 0.4, TNP: 1, SID: "a"},
			},
			want: "sp|P2|B_HUMAN",
		},
		{
			name: "a protein named only as indistinguishable or parent is never chosen over one with a weight",
			mapped: map[string]raz.MappedProtein{
				"sp|P1|A_HUMAN": {W: 0, GW: 0, TNP: 1, SID: "b"},
				"sp|P0|Z_HUMAN": listed,
			},
			want: "sp|P1|A_HUMAN",
		},
		{
			name:   "the one protein mapped",
			mapped: map[string]raz.MappedProtein{"sp|P1|A_HUMAN": listed},
			want:   "sp|P1|A_HUMAN",
		},
		{
			name:   "no razor when no protein has a weight of its own",
			mapped: map[string]raz.MappedProtein{"sp|P1|A_HUMAN": listed, "sp|P2|B_HUMAN": listed},
			want:   "",
		},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			// Go visits a map in a different order every time
			for run := 0; run < 20; run++ {
				if got := razorProtein(tt.mapped, "rev_"); got != tt.want {
					t.Fatalf("run %d: razorProtein() = %q, want %q", run, got, tt.want)
				}
			}
		})
	}
}

// Without a decoy tag no protein is taken for a decoy, and the tie goes by group sibling ID and name
func TestRazorProtein_NoDecoyTag(t *testing.T) {

	mapped := map[string]raz.MappedProtein{
		"sp|P1|A_HUMAN":     {W: 0.5, GW: 0.5, TNP: 2, SID: "a"},
		"rev_sp|P2|B_HUMAN": {W: 0.5, GW: 0.5, TNP: 2, SID: "a"},
	}

	if got := razorProtein(mapped, ""); got != "rev_sp|P2|B_HUMAN" {
		t.Fatalf("razorProtein() = %q, want rev_sp|P2|B_HUMAN", got)
	}
}

// razorOf runs RazorFilter, in a workspace of its own, on a protXML whose proteins, all of one
// group sibling ID, each hold peptide with the weight given and list the others as its parents,
// and returns the proteins the peptide is marked razor on
func razorOf(t *testing.T, peptide string, proteins []string, weights []float64, peptides []int) []string {

	t.Helper()

	// RazorFilter keeps its assignment in the workspace, so each run starts a fresh one
	t.Chdir(t.TempDir())
	os.Mkdir(sys.MetaDir(), sys.FilePermission())

	p := id.ProtXML{DecoyTag: "rev_"}
	for i, name := range proteins {
		var parents []string
		for _, other := range proteins {
			if other != name {
				parents = append(parents, other)
			}
		}
		p.Groups = append(p.Groups, id.GroupIdentification{Proteins: id.ProtIDList{{
			ProteinName:         name,
			TotalNumberPeptides: peptides[i],
			GroupSiblingID:      "a",
			PeptideIons: []id.PeptideIonIdentification{{
				PeptideSequence:      peptide,
				Charge:               3,
				Weight:               weights[i],
				GroupWeight:          weights[i],
				PeptideParentProtein: parents,
			}},
		}}})
	}

	p = RazorFilter(p)

	var razor []string
	for _, g := range p.Groups {
		for _, pr := range g.Proteins {
			if pr.PeptideIons[0].Razor == 1 {
				razor = append(razor, pr.ProteinName)
			}
		}
	}
	return razor
}

// RazorFilter marks the razor peptide of VKPKAAKPK on a histone, not on the reversed histone that
// holds it with no weight, which the reports would then have dropped as a decoy
func TestRazorFilter_DecoyWithoutWeight(t *testing.T) {

	histones := []string{"sp|P16401|H15_HUMAN", "sp|P16403|H12_HUMAN", "sp|P10412|H14_HUMAN", "rev_sp|P16403|H12_HUMAN"}

	for run := 0; run < 10; run++ {
		t.Run(fmt.Sprint(run), func(t *testing.T) {
			razor := razorOf(t, "VKPKAAKPK", histones, []float64{0.33, 0.33, 0.33, 0}, []int{2, 1, 2, 0})
			if len(razor) != 1 || razor[0] != "sp|P10412|H14_HUMAN" {
				t.Fatalf("VKPKAAKPK is razor to %q, want only sp|P10412|H14_HUMAN", razor)
			}
		})
	}
}

// RazorFilter gives the decoy tag of the protXML to the tie-break: a target and a decoy tied on
// group weight and on peptides, the decoy first by name, leave the peptide on the target
func TestRazorFilter_TargetBeforeDecoyOnATie(t *testing.T) {

	for run := 0; run < 10; run++ {
		t.Run(fmt.Sprint(run), func(t *testing.T) {
			razor := razorOf(t, "PEPTIDEK", []string{"sp|P1|A_HUMAN", "rev_sp|P2|B_HUMAN"}, []float64{0.5, 0.5}, []int{2, 2})
			if len(razor) != 1 || razor[0] != "sp|P1|A_HUMAN" {
				t.Fatalf("PEPTIDEK is razor to %q, want only sp|P1|A_HUMAN", razor)
			}
		})
	}
}

// RazorFilter leaves a peptide on a target that ties a decoy on group weight even when the decoy
// has more peptides: neither the decoy nor C, which holds the peptide with less weight, takes it
func TestRazorFilter_TargetBeforeDecoyTiedOnGroupWeight(t *testing.T) {

	for run := 0; run < 10; run++ {
		t.Run(fmt.Sprint(run), func(t *testing.T) {
			razor := razorOf(t, "PEPTIDEK", []string{"sp|P1|A_HUMAN", "rev_sp|P2|B_HUMAN", "sp|P3|C_HUMAN"}, []float64{0.4, 0.4, 0.2}, []int{1, 2, 5})
			if len(razor) != 1 || razor[0] != "sp|P1|A_HUMAN" {
				t.Fatalf("PEPTIDEK is razor to %q, want only sp|P1|A_HUMAN", razor)
			}
		})
	}
}
