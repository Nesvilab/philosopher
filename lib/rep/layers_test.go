package rep

import (
	"os"
	"testing"

	"github.com/Nesvilab/philosopher/lib/dat"
	"github.com/Nesvilab/philosopher/lib/sys"
)

// The search reports ADKLLKK, spelled as in a decoy, for a peptide of N-myc-interactor, which holds
// it as ADKILKK. The PSM takes the protein's spelling, and so must its ion and its peptide: they
// used to keep the search's spelling, the ion lost its sequence and positions, and neither found
// the PSM to count. The ion and the peptide also take the PSM's flanking residues, those of the
// protein it is reported on, rather than those of the protein the search reported.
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
			MappedProteins:     map[string]string{},
			MappedGenes:        map[string]struct{}{},
		}},
		Ions: IonEvidenceList{
			{Sequence: "ADKLLKK", ModifiedSequence: "ADKLLKK", Protein: nmi, PrevAA: "R", NextAA: "G", ChargeState: 2, PeptideMass: 814.5276, MappedProteins: map[string]int{}, MappedGenes: map[string]struct{}{}},
			// an ion no PSM is left for keeps its own sequence
			{Sequence: "PEPTIDEK", ModifiedSequence: "PEPTIDEK", Protein: nmi, ChargeState: 2, PeptideMass: 927.4549, MappedProteins: map[string]int{}, MappedGenes: map[string]struct{}{}},
		},
		Peptides: PeptideEvidenceList{
			{Sequence: "ADKLLKK", Protein: nmi, PrevAA: "R", NextAA: "G", MappedProteins: map[string]int{}, MappedGenes: map[string]struct{}{}},
		},
	}

	evi.UpdateLayerswithDatabase("", "rev_")
	evi = evi.SyncPSMToPeptides("rev_")
	evi = evi.SyncPSMToPeptideIons("rev_")

	psm, ion, pep := evi.PSM[0], evi.Ions[0], evi.Peptides[0]
	if psm.Peptide != "ADKILKK" || psm.ProteinStart != 12 || psm.ProteinEnd != 18 {
		t.Fatalf("PSM = %s %d-%d, want ADKILKK 12-18", psm.Peptide, psm.ProteinStart, psm.ProteinEnd)
	}
	if ion.Sequence != psm.Peptide || ion.ModifiedSequence != "ADKILKK" || ion.ProteinStart != 12 || ion.ProteinEnd != 18 {
		t.Errorf("ion = %q %q %d-%d, want the PSM's ADKILKK 12-18", ion.Sequence, ion.ModifiedSequence, ion.ProteinStart, ion.ProteinEnd)
	}
	if pep.Sequence != psm.Peptide || pep.ProteinStart != 12 || pep.ProteinEnd != 18 {
		t.Errorf("peptide = %q %d-%d, want the PSM's ADKILKK 12-18", pep.Sequence, pep.ProteinStart, pep.ProteinEnd)
	}
	if len(ion.Spectra) != 1 || pep.Spc != 1 {
		t.Errorf("spectral counts: ion %d, peptide %d, want the PSM counted in both", len(ion.Spectra), pep.Spc)
	}
	if psm.PrevAA != "V" || psm.NextAA != "K" || ion.PrevAA != "V" || ion.NextAA != "K" || pep.PrevAA != "V" || pep.NextAA != "K" {
		t.Errorf("flanks: PSM %s/%s, ion %s/%s, peptide %s/%s, want V/K, the protein's, on all three", psm.PrevAA, psm.NextAA, ion.PrevAA, ion.NextAA, pep.PrevAA, pep.NextAA)
	}

	other := evi.Ions[1]
	if other.Sequence != "PEPTIDEK" || other.ModifiedSequence != "PEPTIDEK" {
		t.Errorf("ion without a PSM = %q %q, want it unchanged", other.Sequence, other.ModifiedSequence)
	}

}
