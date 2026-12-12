package pip

import (
	"path/filepath"
	"testing"
)

// filterProtXML picks the protXML the FDR filtering step gets: the one the directives name, else
// the combined one with the integrated reports, else none when abacus needs no protein report,
// else the dataset's own.
func TestFilterProtXML(t *testing.T) {

	tests := []struct {
		name       string
		pox        string
		integrated string
		protein    bool
		want       string
	}{
		{name: "named", pox: "my.prot.xml", integrated: "yes", want: "my.prot.xml"},
		{name: "integrated reports", integrated: "yes", want: filepath.Join("top", "combined.prot.xml")},
		{name: "no integrated reports, no abacus protein report", integrated: "no", want: ""},
		{name: "no integrated reports, abacus protein report", integrated: "no", protein: true, want: "interact.prot.xml"},
		{name: "integrated reports unset", want: "interact.prot.xml"},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {

			var p Directives
			p.Filter.Pox = tt.pox
			p.Steps.IntegratedReports = tt.integrated
			p.Abacus.Protein = tt.protein

			if got := filterProtXML(p, "top"); got != tt.want {
				t.Errorf("filterProtXML = %q, want %q", got, tt.want)
			}
		})
	}
}

// The pipeline stops before its first step when its FDR filtering step would run the group FDR
// with the 2D method: with 2d set, or with a protXML and sequential not set.
func TestCheckFDRFiltering(t *testing.T) {

	tests := []struct {
		name       string
		filtering  string
		group      string
		twoD, seq  bool
		integrated string
		wantErr    bool
	}{
		{name: "no filtering step", filtering: "no", group: "mods", twoD: true, integrated: "yes"},
		{name: "group with 2d", filtering: "yes", group: "mods", twoD: true, integrated: "yes", wantErr: true},
		{name: "group, a protXML and no method", filtering: "yes", group: "mods", integrated: "yes", wantErr: true},
		{name: "group with sequential", filtering: "yes", group: "mods", seq: true, integrated: "yes"},
		{name: "group with 2d but no protXML", filtering: "yes", group: "mods", twoD: true, integrated: "no"},
		{name: "2d without group", filtering: "yes", twoD: true, integrated: "yes"},
		{name: "unreadable group", filtering: "yes", group: "delta", seq: true, integrated: "yes", wantErr: true},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {

			var p Directives
			p.Steps.FDRFiltering = tt.filtering
			p.Steps.IntegratedReports = tt.integrated
			p.Filter.Group = tt.group
			p.Filter.TwoD = tt.twoD
			p.Filter.Seq = tt.seq

			err := CheckFDRFiltering(p)
			if (err != nil) != tt.wantErr {
				t.Errorf("CheckFDRFiltering error = %v, wantErr %v", err, tt.wantErr)
			}
		})
	}
}
