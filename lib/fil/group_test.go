package fil

import (
	"reflect"
	"strings"
	"testing"

	"github.com/Nesvilab/philosopher/lib/id"
	"github.com/Nesvilab/philosopher/lib/mod"
)

func TestParseGroupVariables(t *testing.T) {

	tests := []struct {
		name    string
		spec    string
		want    []string
		wantErr bool
	}{
		{name: "no grouping", spec: "", want: nil},
		{name: "none is no grouping", spec: "none", want: nil},
		{name: "one variable", spec: "ntt", want: []string{"ntt"}},
		{name: "case and spaces", spec: " NTT , Pe ", want: []string{"ntt", "pe"}},
		{name: "canonical order", spec: "mods,ntt", want: []string{"ntt", "mods"}},
		{name: "deduplicated", spec: "pe,pe", want: []string{"pe"}},
		{name: "all three", spec: "mods,pe,ntt", want: []string{"ntt", "pe", "mods"}},
		{name: "unknown variable", spec: "ntt,delta", wantErr: true},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {

			got, err := ParseGroupVariables(tt.spec)

			if (err != nil) != tt.wantErr {
				t.Fatalf("ParseGroupVariables(%q) error = %v, wantErr %v", tt.spec, err, tt.wantErr)
			}
			if tt.wantErr {
				return
			}
			if !reflect.DeepEqual(got, tt.want) {
				t.Errorf("ParseGroupVariables(%q) = %v, want %v", tt.spec, got, tt.want)
			}
		})
	}
}

// the PE= tag is read as MSFragger's XMLWriter.patternPE reads it: a space, PE=, digits
func TestProteinExistencePattern(t *testing.T) {

	tests := []struct {
		header string
		want   string
	}{
		{header: "sp|P12345|ABC_HUMAN A protein OS=Homo sapiens OX=9606 GN=ABC PE=1 SV=2", want: "1"},
		{header: "rev_sp|P12345|ABC_HUMAN A protein OS=Homo sapiens GN=ABC PE=5 SV=1", want: "5"},
		{header: "sp|P12345|ABC_HUMAN PE=2", want: "2"},
		{header: "tr|A0A123|A0A123_HUMAN A protein OS=Homo sapiens GN=ABC SV=1", want: ""},
		{header: "sp|P12345|ABC_HUMAN nothing here PE=X SV=1", want: ""},
		// no space before PE=, as in a description that ends in it: MSFragger does not match it
		{header: "sp|P12345|ABC_HUMAN somethingPE=3 SV=1", want: ""},
	}

	for _, tt := range tests {
		t.Run(tt.header, func(t *testing.T) {

			var got string
			if m := proteinExistence.FindStringSubmatch(tt.header); m != nil {
				got = m[1]
			}

			if got != tt.want {
				t.Errorf("PE of %q = %q, want %q", tt.header, got, tt.want)
			}
		})
	}
}

func TestAssignProteinEvidence(t *testing.T) {

	pe := map[string]int32{
		"sp|P1|ONE":     1,
		"sp|P2|TWO":     2,
		"sp|P5|FIVE":    5,
		"rev_sp|P1|ONE": 1,
	}

	psms := id.PepIDListPtrs{
		// the lowest PE among the proteins the peptide maps to wins, as in MSFragger
		{Peptide: "AAAAK", Protein: "sp|P5|FIVE", AlternativeProteins: map[string]string{"sp|P2|TWO": "", "sp|P1|ONE": ""}},
		// a single protein
		{Peptide: "CCCCK", Protein: "sp|P2|TWO", AlternativeProteins: map[string]string{}},
		// no protein carries a PE= tag
		{Peptide: "DDDDK", Protein: "sp|P9|NINE", AlternativeProteins: map[string]string{"sp|P8|EIGHT": ""}},
		// decoys are read the same way
		{Peptide: "EEEEK", Protein: "rev_sp|P1|ONE", AlternativeProteins: map[string]string{}},
	}

	AssignProteinEvidence(psms, pe)

	want := []int32{1, 2, id.NoProteinEvidence, 1}
	for i := range psms {
		if psms[i].ProteinEvidence != want[i] {
			t.Errorf("%s: ProteinEvidence = %d, want %d", psms[i].Peptide, psms[i].ProteinEvidence, want[i])
		}
	}

	if got := id.ProteinEvidenceLabel(psms[2].ProteinEvidence); got != id.NoProteinEvidenceLabel {
		t.Errorf("label of no Protein Evidence = %q, want %q", got, id.NoProteinEvidenceLabel)
	}
}

// a PSM carrying no PE at all must not be given one by a database that has none either
func TestAssignProteinEvidenceWithoutDatabase(t *testing.T) {

	psms := id.PepIDListPtrs{{Peptide: "AAAAK", Protein: "sp|P1|ONE"}}

	AssignProteinEvidence(psms, nil)

	if psms[0].ProteinEvidence != id.NoProteinEvidence {
		t.Errorf("ProteinEvidence = %d, want %d", psms[0].ProteinEvidence, id.NoProteinEvidence)
	}
}

func variableMod(aa string, mass float64) mod.Modification {
	return mod.Modification{AminoAcid: aa, MassDiff: mass, Variable: true}
}

func TestModificationProfile(t *testing.T) {

	common := parseModList("M:15.9949,n:42.0106")

	tests := []struct {
		name string
		mods []mod.Modification
		want string
	}{
		{name: "no variable modification", mods: nil, want: modsUnmodified},
		{name: "fixed only", mods: []mod.Modification{{AminoAcid: "C", MassDiff: 57.0215}}, want: modsUnmodified},
		{name: "a named one", mods: []mod.Modification{variableMod("M", 15.9949)}, want: modsCommon},
		{name: "a named terminal one", mods: []mod.Modification{variableMod("N-term", 42.0106)}, want: modsCommon},
		{name: "two named ones", mods: []mod.Modification{variableMod("M", 15.9949), variableMod("N-term", 42.0106)}, want: modsCommon},
		{name: "one that is not named", mods: []mod.Modification{variableMod("S", 79.9663)}, want: modsRare},
		{name: "a named one and another", mods: []mod.Modification{variableMod("M", 15.9949), variableMod("S", 79.9663)}, want: modsRare},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {

			psm := &id.PeptideIdentification{Modifications: mod.ModificationsSlice{IndexSlice: tt.mods}}

			if got := modificationProfile(psm, common); got != tt.want {
				t.Errorf("modificationProfile() = %q, want %q", got, tt.want)
			}
		})
	}
}

// a --mods entry names the same modification however its mass is written
func TestParseModListNormalizesTheMass(t *testing.T) {

	set := parseModList("M:15.99491,n:42.01,C-term:0.9840")

	for _, want := range []string{"M:15.9949", "n:42.0100", "c:0.9840"} {
		if _, ok := set[want]; !ok {
			t.Errorf("parseModList did not produce %q, got %v", want, set)
		}
	}
}

func TestAssignGroups(t *testing.T) {

	psms := id.PepIDListPtrs{
		{Peptide: "AAAAK", NumberOfEnzymaticTermini: 2, ProteinEvidence: 1},
		{Peptide: "CCCCK", NumberOfEnzymaticTermini: 1, ProteinEvidence: id.NoProteinEvidence,
			Modifications: mod.ModificationsSlice{IndexSlice: []mod.Modification{variableMod("M", 15.9949)}}},
	}

	tests := []struct {
		vars []string
		want []string
	}{
		// the NTT label is the num_tol_term itself; MSFragger's own group number is this plus one
		{vars: []string{GroupNTT}, want: []string{"NTT=2", "NTT=1"}},
		{vars: []string{GroupPE}, want: []string{"PE=1", "PE=NA"}},
		{vars: []string{GroupMods}, want: []string{"Mods=unmodified", "Mods=common"}},
		{vars: []string{GroupNTT, GroupPE, GroupMods}, want: []string{"NTT=2|PE=1|Mods=unmodified", "NTT=1|PE=NA|Mods=common"}},
	}

	for _, tt := range tests {
		t.Run(strings.Join(tt.vars, ","), func(t *testing.T) {

			AssignGroups(psms, tt.vars, "M:15.9949")

			for i := range psms {
				if psms[i].Class != tt.want[i] {
					t.Errorf("%s: group = %q, want %q", psms[i].Peptide, psms[i].Class, tt.want[i])
				}
			}
		})
	}
}

// the groups keep the keys their entries were held under, so that two spectra of the same
// name in different files stay apart
func TestGroupsOf(t *testing.T) {

	input := map[string]id.PepIDListPtrs{
		"scan=1#a.mzML": {{Peptide: "AAAAK", Class: "NTT=2"}},
		"scan=1#b.mzML": {{Peptide: "CCCCK", Class: "NTT=1"}},
		"scan=2#a.mzML": {{Peptide: "DDDDK", Class: "NTT=2"}},
	}

	labels, groups := groupsOf(input)

	if !reflect.DeepEqual(labels, []string{"NTT=1", "NTT=2"}) {
		t.Fatalf("labels = %v, want [NTT=1 NTT=2]", labels)
	}

	if len(groups["NTT=2"]) != 2 || len(groups["NTT=1"]) != 1 {
		t.Fatalf("group sizes = %d and %d, want 2 and 1", len(groups["NTT=2"]), len(groups["NTT=1"]))
	}

	for _, k := range []string{"scan=1#a.mzML", "scan=2#a.mzML"} {
		if _, ok := groups["NTT=2"][k]; !ok {
			t.Errorf("group NTT=2 lost the entry held under %q", k)
		}
	}
}
