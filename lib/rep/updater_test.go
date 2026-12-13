package rep

import (
	"os"
	"reflect"
	"testing"

	"github.com/Nesvilab/philosopher/lib/dat"
	"github.com/Nesvilab/philosopher/lib/mod"
	"github.com/Nesvilab/philosopher/lib/sys"
)

func TestRemoveNonRazorProteinsNotPresentInPsms(t *testing.T) {

	evi := Evidence{
		PSM: PSMEvidenceList{
			{Protein: "sp|P1|A"},
			{Protein: "sp|P7|G", MappedProteins: map[string]string{"sp|P5|E": ""}},
		},
		Proteins: ProteinEvidenceList{
			{PartHeader: "sp|P1|A"},
			{PartHeader: "sp|P2|B"},
			{PartHeader: "sp|P3|C"},
			{PartHeader: "rev_sp|P4|D"},
			{PartHeader: "sp|P5|E"},
			{PartHeader: "sp|P6|F"},
			{PartHeader: "sp|P7|G"},
			{PartHeader: "sp|P8|H"},
		},
	}

	evi = evi.RemoveNonRazorProteinsNotPresentInPsms("rev_")

	var got []string
	for _, p := range evi.Proteins {
		got = append(got, p.PartHeader)
	}

	want := []string{"sp|P1|A", "rev_sp|P4|D", "sp|P5|E", "sp|P7|G"}
	if !reflect.DeepEqual(got, want) {
		t.Errorf("proteins = %q, want %q", got, want)
	}
}

// oxidationOn4L is an oxidation the search placed on the fourth residue of ADKLLKK, an L
var oxidationOn4L = mod.Modification{Index: "L#4#129.0790", Name: "Oxidation", AminoAcid: "L", MassDiff: 15.9949, Position: 4, Type: mod.Assigned, Variable: true}

// The search reports ADKLLKK, spelled as in a decoy, for a peptide of N-myc-interactor, which holds
// it as ADKILKK. The PSM takes the protein's spelling, and so must its ion and its peptide: they
// used to keep the search's spelling, the ion lost its sequence and positions, and neither found
// the PSM to count. The ion and the peptide also take the PSM's flanking residues, those of the
// protein it is reported on, rather than those of the protein the search reported, and their
// modifications sit on the residue of the protein's spelling, as the PSM's do.
func TestUpdateLayerswithDatabase_ILSpellingOfTheProtein(t *testing.T) {

	t.Chdir(t.TempDir())
	os.Mkdir(sys.MetaDir(), sys.FilePermission())

	const nmi = "sp|Q13287|NMI_HUMAN"
	fasta := ">" + nmi + " N-myc-interactor OS=Homo sapiens OX=9606 GN=NMI PE=1 SV=2\nMAVITFVEIGVADKILKKKEYPLYINQTPEPTIDEKR\n"
	if e := os.WriteFile("db.fas", []byte(fasta), sys.FilePermission()); e != nil {
		t.Fatal(e)
	}
	db := dat.New()
	db.ProcessDBAndSerialize("db.fas", "rev_", false)
	db.Serialize()

	evi := Evidence{
		PSM: PSMEvidenceList{{
			Spectrum:           "run.18872.18872.2",
			SpectrumFile:       "run",
			Peptide:            "ADKLLKK",
			Protein:            nmi,
			PrevAA:             "V",
			NextAA:             "K",
			AssumedCharge:      2,
			CalcNeutralPepMass: 814.5276,
			Modifications:      mod.ModificationsSlice{IndexSlice: []mod.Modification{oxidationOn4L}},
			MappedProteins:     map[string]string{},
			MappedGenes:        map[string]struct{}{},
		}},
		Ions: IonEvidenceList{
			{Sequence: "ADKLLKK", ModifiedSequence: "ADKL[129]LKK", Protein: nmi, PrevAA: "R", NextAA: "G", ChargeState: 2, PeptideMass: 814.5276,
				Modifications: mod.ModificationsSlice{IndexSlice: []mod.Modification{oxidationOn4L}}, MappedProteins: map[string]int{}, MappedGenes: map[string]struct{}{}},
			// an ion no PSM is left for keeps its own sequence
			{Sequence: "PEPTIDEK", ModifiedSequence: "PEPTIDEK", Protein: nmi, ChargeState: 2, PeptideMass: 927.4549, MappedProteins: map[string]int{}, MappedGenes: map[string]struct{}{}},
		},
		Peptides: PeptideEvidenceList{
			{Sequence: "ADKLLKK", Protein: nmi, PrevAA: "R", NextAA: "G",
				Modifications: mod.ModificationsSlice{IndexSlice: []mod.Modification{oxidationOn4L}}, MappedProteins: map[string]int{}, MappedGenes: map[string]struct{}{}},
		},
	}

	evi.UpdateLayerswithDatabase("", "rev_")
	evi = evi.SyncPSMToPeptides("rev_")
	evi = evi.SyncPSMToPeptideIons("rev_")

	psm, ion, pep := evi.PSM[0], evi.Ions[0], evi.Peptides[0]
	if psm.Peptide != "ADKILKK" || psm.ProteinStart != 12 || psm.ProteinEnd != 18 {
		t.Fatalf("PSM = %s %d-%d, want ADKILKK 12-18", psm.Peptide, psm.ProteinStart, psm.ProteinEnd)
	}
	if ion.Sequence != psm.Peptide || ion.ModifiedSequence != "ADKI[129]LKK" || ion.ProteinStart != 12 || ion.ProteinEnd != 18 {
		t.Errorf("ion = %q %q %d-%d, want the PSM's ADKILKK ADKI[129]LKK 12-18", ion.Sequence, ion.ModifiedSequence, ion.ProteinStart, ion.ProteinEnd)
	}
	if pep.Sequence != psm.Peptide || pep.ProteinStart != 12 || pep.ProteinEnd != 18 || pep.SearchedSequence != "ADKLLKK" {
		t.Errorf("peptide = %q %d-%d searched as %q, want the PSM's ADKILKK 12-18, searched as ADKLLKK", pep.Sequence, pep.ProteinStart, pep.ProteinEnd, pep.SearchedSequence)
	}
	if len(ion.Spectra) != 1 || pep.Spc != 1 {
		t.Errorf("spectral counts: ion %d, peptide %d, want the PSM counted in both", len(ion.Spectra), pep.Spc)
	}
	if psm.PrevAA != "V" || psm.NextAA != "K" || ion.PrevAA != "V" || ion.NextAA != "K" || pep.PrevAA != "V" || pep.NextAA != "K" {
		t.Errorf("flanks: PSM %s/%s, ion %s/%s, peptide %s/%s, want V/K, the protein's, on all three", psm.PrevAA, psm.NextAA, ion.PrevAA, ion.NextAA, pep.PrevAA, pep.NextAA)
	}

	// the oxidation sits on the residue the protein holds, I, in all three, as it is written in
	// Assigned Modifications
	for _, layer := range []struct {
		name string
		mods mod.ModificationsSlice
	}{{"PSM", psm.Modifications}, {"ion", ion.Modifications}, {"peptide", pep.Modifications}} {
		assigned, _ := getModsList(layer.mods.ToMap().Index)
		if len(assigned) != 1 || assigned[0] != "4I(15.9949)" || layer.mods.IndexSlice[0].Index != "I#4#129.0790" {
			t.Errorf("%s modifications = %v %v, want 4I(15.9949) indexed I#4#129.0790", layer.name, assigned, layer.mods.IndexSlice)
		}
	}

	other := evi.Ions[1]
	if other.Sequence != "PEPTIDEK" || other.ModifiedSequence != "PEPTIDEK" {
		t.Errorf("ion without a PSM = %q %q, want it unchanged", other.Sequence, other.ModifiedSequence)
	}

}

// A PSM the razor assignment moved to a protein that does not hold it between the flanking residues
// the search reported takes its positions and flanks from that protein, and so do its ion and its
// peptide: PEPTIDEK ends one residue before the C-terminus of MSSSKPEPTIDEKW, so W follows it.
func TestUpdateLayerswithDatabase_FlanksOfTheRazorProtein(t *testing.T) {

	t.Chdir(t.TempDir())
	os.Mkdir(sys.MetaDir(), sys.FilePermission())

	const moved = "sp|P99998|MOVED_HUMAN"
	fasta := ">" + moved + " Moved protein OS=Homo sapiens OX=9606 GN=MOVED PE=1 SV=1\nMSSSKPEPTIDEKW\n"
	if e := os.WriteFile("db.fas", []byte(fasta), sys.FilePermission()); e != nil {
		t.Fatal(e)
	}
	db := dat.New()
	db.ProcessDBAndSerialize("db.fas", "rev_", false)
	db.Serialize()

	evi := Evidence{
		PSM: PSMEvidenceList{{
			Spectrum:           "run.100.100.2",
			SpectrumFile:       "run",
			Peptide:            "PEPTIDEK",
			Protein:            moved,
			PrevAA:             "A",
			NextAA:             "R",
			AssumedCharge:      2,
			CalcNeutralPepMass: 927.4549,
			MappedProteins:     map[string]string{},
			MappedGenes:        map[string]struct{}{},
		}},
		Ions: IonEvidenceList{
			{Sequence: "PEPTIDEK", ModifiedSequence: "PEPTIDEK", Protein: moved, PrevAA: "A", NextAA: "R", ChargeState: 2, PeptideMass: 927.4549, MappedProteins: map[string]int{}, MappedGenes: map[string]struct{}{}},
		},
		Peptides: PeptideEvidenceList{
			{Sequence: "PEPTIDEK", Protein: moved, PrevAA: "A", NextAA: "R", MappedProteins: map[string]int{}, MappedGenes: map[string]struct{}{}},
		},
	}

	evi.UpdateLayerswithDatabase("", "rev_")

	psm, ion, pep := evi.PSM[0], evi.Ions[0], evi.Peptides[0]
	if psm.ProteinStart != 6 || psm.ProteinEnd != 13 {
		t.Errorf("PSM positions = %d-%d, want 6-13", psm.ProteinStart, psm.ProteinEnd)
	}
	if psm.PrevAA != "K" || psm.NextAA != "W" || ion.PrevAA != "K" || ion.NextAA != "W" || pep.PrevAA != "K" || pep.NextAA != "W" {
		t.Errorf("flanks: PSM %s/%s, ion %s/%s, peptide %s/%s, want K/W on all three", psm.PrevAA, psm.NextAA, ion.PrevAA, ion.NextAA, pep.PrevAA, pep.NextAA)
	}
}

func TestRespellVariableModifications(t *testing.T) {

	// AIKILKK, as the search spelled it ALKLLKK: positions 2 and 4 changed from L to I
	fixed := mod.Modification{Index: "L#2#128.0950", AminoAcid: "L", MassDiff: 14.9997, Position: 2, Type: mod.Assigned}
	nterm := mod.Modification{Index: "N-term#43.0184", AminoAcid: "N-term", MassDiff: 42.0106, Position: 1, Type: mod.Assigned, Variable: true}
	foreign := mod.Modification{Index: "Z#2#129.0790", AminoAcid: "L", MassDiff: 15.9949, Position: 2, Type: mod.Assigned, Variable: true}
	outside := mod.Modification{Index: "L#9#129.0790", AminoAcid: "L", MassDiff: 15.9949, Position: 9, Type: mod.Assigned, Variable: true}

	got, changed := respellVariableModifications([]mod.Modification{fixed, oxidationOn4L, nterm, foreign, outside}, "AIKILKK")

	if got[1].AminoAcid != "I" || got[1].Index != "I#4#129.0790" {
		t.Errorf("oxidation = %s %s, want I I#4#129.0790", got[1].AminoAcid, got[1].Index)
	}
	for i, m := range []mod.Modification{fixed, nterm, foreign, outside} {
		if g := got[[]int{0, 2, 3, 4}[i]]; !reflect.DeepEqual(g, m) {
			t.Errorf("%s changed to %v: a fixed or terminal modification, one indexed on another residue and one outside the peptide keep theirs", m.Index, g)
		}
	}
	if !reflect.DeepEqual(changed, map[int]string{4: "I"}) {
		t.Errorf("changed positions = %v, want map[4:I]", changed)
	}
}
