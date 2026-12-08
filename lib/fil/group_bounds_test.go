package fil

import (
	"bytes"
	"fmt"
	"strings"
	"testing"

	"github.com/Nesvilab/philosopher/lib/id"

	"github.com/sirupsen/logrus"
)

// groupPSMs builds one PSM per spectrum, all of them in the same group, keyed the way
// GetUniquePSMs keys them.
func groupPSMs(input map[string]id.PepIDListPtrs, label, protein string, prob float64, n int) {

	for i := range n {
		spectrum := fmt.Sprintf("run.%s.%s.%05d.2", label, protein, i)
		input[spectrum] = id.PepIDListPtrs{{
			Spectrum:           spectrum,
			SpectrumFile:       "run",
			Peptide:            fmt.Sprintf("PEPTIDE%sK", strings.ToUpper(label[:1])),
			Protein:            protein,
			AssumedCharge:      2,
			CalcNeutralPepMass: 1000,
			Probability:        prob,
			Class:              label,
		}}
	}
}

// A group the first pass never scored reaches the second pass with no bound of its own. It
// takes the most stringent bound of the groups that were scored, not the zero of a missing
// map entry, which would make it the only group filtered with no lower bound at all.
func TestFilterByGroup_GroupWithoutAFirstPassBound(t *testing.T) {

	input := make(map[string]id.PepIDListPtrs)

	// the group the first pass scored, which converged to 0.99 there
	groupPSMs(input, "scored", "sp|P1|A_HUMAN", 0.999, 5)

	// the group only this pass produced: without a bound its threshold falls to 0.20
	groupPSMs(input, "unscored", "sp|P2|B_HUMAN", 0.995, 10)
	groupPSMs(input, "unscored", "sp|P3|C_HUMAN", 0.20, 30)
	groupPSMs(input, "unscored", "rev_sp|P3|C_HUMAN", 0.10, 1)

	bounds := map[string]float64{"scored": 0.99}

	filtered, thresholds := filterByGroup(input, 0.01, "PSM", "rev_", bounds)

	if got, want := thresholds["unscored"], 0.995; got != want {
		t.Errorf("the unscored group converged to %g, want %g: it was filtered no lower than the bound of the scored group", got, want)
	}

	kept := 0
	for _, i := range filtered {
		if i.Class == "unscored" {
			kept++
		}
	}
	if want := 10; kept != want {
		t.Errorf("the unscored group kept %d PSMs, want %d: unbounded it keeps the 40 down to 0.20", kept, want)
	}

	if got, want := thresholds["scored"], 0.999; got != want {
		t.Errorf("the scored group converged to %g, want %g", got, want)
	}
	if got, want := len(filtered), 15; got != want {
		t.Errorf("%d PSMs passed, want %d", got, want)
	}
}

func TestBoundFor(t *testing.T) {

	bounds := map[string]float64{"a": 0.30, "b": 0.90, "c": 0.50}

	if got, want := boundFor(bounds, "b", "PSM"), 0.90; got != want {
		t.Errorf("boundFor(b) = %g, want %g, the bound it was given", got, want)
	}
	if got, want := boundFor(bounds, "d", "PSM"), 0.90; got != want {
		t.Errorf("boundFor(d) = %g, want %g, the most stringent bound of the groups that have one", got, want)
	}
	if got, want := boundFor(map[string]float64{}, "d", "PSM"), 0.0; got != want {
		t.Errorf("boundFor with no bounds = %g, want %g", got, want)
	}
	// the sequential filter bounds the PSM level at zero, and a group missing from that map
	// must still come out unbounded rather than picking up a threshold of another level
	if got, want := boundFor(zeroBounds(bounds), "d", "PSM"), 0.0; got != want {
		t.Errorf("boundFor(d) under zero bounds = %g, want %g", got, want)
	}
}

// The counts the thin-group warning reads are the ones the filter itself works on: every
// entry at the PSM level, the best-scoring entry of each peptide or ion at the other two.
func TestGroupProfile(t *testing.T) {

	group := map[string]id.PepIDListPtrs{
		"PEPTIDEK": {
			{Peptide: "PEPTIDEK", Protein: "sp|P1|A_HUMAN", Probability: 0.9},
			{Peptide: "PEPTIDEK", Protein: "sp|P1|A_HUMAN", Probability: 0.8},
		},
		"KEDITPEPR": {
			{Peptide: "KEDITPEPR", Protein: "rev_sp|P1|A_HUMAN", Probability: 0.7},
		},
		"empty": {},
	}

	if targets, decoys := groupProfile(group, "PSM", "rev_"); targets != 2 || decoys != 1 {
		t.Errorf("PSM level: %d targets and %d decoys, want 2 and 1", targets, decoys)
	}
	if targets, decoys := groupProfile(group, "Peptide", "rev_"); targets != 1 || decoys != 1 {
		t.Errorf("peptide level: %d targets and %d decoys, want 1 and 1", targets, decoys)
	}
}

// A group that cannot support the FDR it is filtered at is reported and then filtered anyway.
func TestWarnThinGroup(t *testing.T) {

	tests := []struct {
		name    string
		targets int
		decoys  int
		want    string
	}{
		{name: "no decoy", targets: 500, decoys: 0, want: "holds no decoy"},
		{name: "too few targets for one decoy", targets: 50, decoys: 2, want: "fewer than the 100"},
		{name: "no decoy and too few targets", targets: 4, decoys: 0, want: "holds no decoy"},
		{name: "large enough", targets: 1000, decoys: 5, want: ""},
		{name: "exactly large enough", targets: 100, decoys: 5, want: ""},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {

			group := make(map[string]id.PepIDListPtrs)
			groupPSMs(group, "ntt=2", "sp|P1|A_HUMAN", 0.9, tt.targets)
			groupPSMs(group, "ntt=2", "rev_sp|P1|A_HUMAN", 0.5, tt.decoys)

			var buf bytes.Buffer
			out := logrus.StandardLogger().Out
			logrus.SetOutput(&buf)
			warnThinGroup(group, 0.01, "PSM", "ntt=2", "rev_")
			logrus.SetOutput(out)

			logged := buf.String()
			switch {
			case tt.want == "" && strings.Contains(logged, "level=warning"):
				t.Errorf("warned on a group of %d targets and %d decoys: %s", tt.targets, tt.decoys, logged)
			case tt.want != "" && !strings.Contains(logged, tt.want):
				t.Errorf("warning for %d targets and %d decoys is %q, want it to hold %q", tt.targets, tt.decoys, logged, tt.want)
			}
		})
	}
}
