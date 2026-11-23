package inf

import (
	"testing"

	"github.com/Nesvilab/philosopher/lib/dat"
	"github.com/Nesvilab/philosopher/lib/uti"
)

// Coverage counts every residue that any of the protein's peptides covers, wherever each
// peptide occurs, and nothing else.
func TestCalculateProteinCoverage(t *testing.T) {

	db := dat.Base{Records: []dat.Record{
		{PartHeader: "sp|P1|A_HUMAN", Sequence: "AAAAKBBBBKCCCCK"},
		{PartHeader: "sp|P2|B_HUMAN", Sequence: "PEPKPEPKXXXX"},
	}}
	peptides := map[string][]string{
		// AAAAK and AKBBB overlap on residues 3-4: 0-7 and 10-14 are covered
		"sp|P1|A_HUMAN": {"AAAAK", "CCCCK", "CCCCK", "AKBBB", "NOTHEREK"},
		// PEPK occurs twice; the protein's own X residues are not covered
		"sp|P2|B_HUMAN": {"PEPK"},
		// not in the database
		"sp|P3|C_HUMAN": {"PEPK"},
	}
	want := map[string]float64{
		"sp|P1|A_HUMAN": uti.Round(13.0/15*100, 5, 2),
		"sp|P2|B_HUMAN": uti.Round(8.0/12*100, 5, 2),
		"sp|P3|C_HUMAN": 0,
	}

	for run := range 20 {
		got := calculateProteinCoverage(peptides, db)
		for protein, w := range want {
			if got[protein] != w {
				t.Fatalf("run %d: %s coverage %g, want %g", run, protein, got[protein], w)
			}
		}
	}
}
