package rep

import (
	"errors"
	"fmt"
	"github.com/Nesvilab/philosopher/lib/mod"
	"os"
	"regexp"
	"strconv"
	"strings"
	"unicode"

	"github.com/Nesvilab/philosopher/lib/dat"
	"github.com/Nesvilab/philosopher/lib/id"
	"github.com/Nesvilab/philosopher/lib/raz"
	"github.com/Nesvilab/philosopher/lib/uti"
)

// PeptideMap struct
type PeptideMap struct {
	Sequence  string
	IonForm   string
	Protein   string
	ProteinID string
	Gene      string
	Proteins  map[string]int
}

// UpdateNumberOfEnzymaticTermini collects the NTT from ProteinProphet
// and passes along to the final Protein structure.
//
// It runs after the filtering, so for the few PSMs ProteinProphet re-mapped, the NTT reported
// here is not the num_tol_term of the pepXML that --group ntt put the PSM in a group by.
func (evi *Evidence) UpdateNumberOfEnzymaticTermini(decoyTag string) {

	// restore the original prot.xml output
	var p id.ProtIDList
	p.Restore()

	// collect the updated ntt for each peptide-protein pair
	//var nttPeptidetoProptein = make(map[string]uint8)
	type k struct {
		a string
		b string
	}
	var nttPeptidetoProptein = make(map[k]uint8)

	for _, i := range p {
		for _, j := range i.PeptideIons {
			if !strings.Contains(i.ProteinName, decoyTag) {
				nttPeptidetoProptein[k{j.PeptideSequence, i.ProteinName}] = j.NumberOfEnzymaticTermini
			}
		}
	}

	for i := range evi.PSM {
		if ntt, ok := nttPeptidetoProptein[k{evi.PSM[i].Peptide, evi.PSM[i].Protein}]; ok {
			evi.PSM[i].NumberOfEnzymaticTermini = ntt
		}
	}
}

// UpdateIonStatus pushes back to ion and psm evideces the uniqueness and razorness status of each peptide and ion
func (evi *Evidence) UpdateIonStatus(decoyTag string) {

	var uniqueIons = make(map[id.IonFormType]bool)
	var razorIons = make(map[id.IonFormType]string)
	var uniquePeptides = make(map[string]string)
	var razorPeptides = make(map[string]string)

	for i := 0; i < len(evi.Proteins); i++ {
		for _, j := range evi.Proteins[i].TotalPeptideIons {

			if j.IsUnique {
				uniqueIons[j.IonForm()] = true
				uniquePeptides[j.Sequence] = evi.Proteins[i].PartHeader
			}

			if j.IsURazor {
				razorIons[j.IonForm()] = evi.Proteins[i].PartHeader
				razorPeptides[j.Sequence] = evi.Proteins[i].PartHeader
			}
		}
	}

	for i := range evi.PSM {
		// the decoy tag checking is a failsafe mechanism to avoid proteins
		// with real complex razor case decisions to pass downstream
		// wrong classifications. If by any chance the protein gets assigned to
		// a razor decoy, this mechanism avoids the replacement

		rp, rOK := razorIons[evi.PSM[i].IonForm()]
		if rOK {

			evi.PSM[i].IsURazor = true

			// we found cases where the peptide maps to both target and decoy but is
			// assigned as razor to the decoy. the IF statement below replaces the
			// decoy by the target but it was removed because in some cases the protein
			// does not pass the FDR filtering.

			evi.PSM[i].MappedProteins[evi.PSM[i].Protein] = evi.PSM[i].PrevAA + "#" + evi.PSM[i].NextAA

			// recover prevAA-nextAA
			altPrt := evi.PSM[i].MappedProteins[rp]
			prevNext := strings.Split(altPrt, "#")

			delete(evi.PSM[i].MappedProteins, rp)

			evi.PSM[i].Protein = rp
			if len(prevNext) > 1 {
				evi.PSM[i].PrevAA = prevNext[0]
				evi.PSM[i].NextAA = prevNext[1]
			}
		}

		if !evi.PSM[i].IsURazor {
			sp, sOK := razorPeptides[evi.PSM[i].Peptide]
			if sOK {

				evi.PSM[i].IsURazor = true

				// we found cases where the peptide maps to both target and decoy but is
				// assigned as razor to the decoy. the IF statement below replaces the
				// decoy by the target but it was removed because in some cases the protein
				// does not pass the FDR filtering.

				evi.PSM[i].MappedProteins[evi.PSM[i].Protein] = evi.PSM[i].PrevAA + "#" + evi.PSM[i].NextAA

				// recover prevAA-nextAA
				altPrt := evi.PSM[i].MappedProteins[sp]
				prevNext := strings.Split(altPrt, "#")

				delete(evi.PSM[i].MappedProteins, sp)

				evi.PSM[i].Protein = sp
				if len(prevNext) > 1 {
					evi.PSM[i].PrevAA = prevNext[0]
					evi.PSM[i].NextAA = prevNext[1]
				}

				if strings.Contains(sp, decoyTag) {
					evi.PSM[i].IsDecoy = true
				}
			}

			_, uOK := uniqueIons[evi.PSM[i].IonForm()]
			if uOK {
				evi.PSM[i].IsUnique = true
			}

			uniquePeptides[evi.PSM[i].Peptide] = evi.PSM[i].Protein
		}
	}

	for i := range evi.Ions {
		rp, rOK := razorIons[evi.Ions[i].IonForm()]
		if rOK {

			evi.Ions[i].IsURazor = true

			evi.Ions[i].MappedProteins[evi.Ions[i].Protein] = 0
			delete(evi.Ions[i].MappedProteins, rp)
			evi.Ions[i].Protein = rp

			if strings.Contains(rp, decoyTag) {
				evi.Ions[i].IsDecoy = true
			}

		}
		_, uOK := uniqueIons[evi.Ions[i].IonForm()]
		if uOK {
			evi.Ions[i].IsUnique = true
		} else {
			evi.Ions[i].IsUnique = false
		}
	}

	for i := range evi.Peptides {
		rp, rOK := razorPeptides[evi.Peptides[i].Sequence]
		if rOK {

			evi.Peptides[i].IsURazor = true

			evi.Peptides[i].MappedProteins[evi.Peptides[i].Protein] = 0
			delete(evi.Peptides[i].MappedProteins, rp)
			evi.Peptides[i].Protein = rp

			if strings.Contains(rp, decoyTag) {
				evi.Peptides[i].IsDecoy = true
			}

		}
		_, uOK := uniquePeptides[evi.Peptides[i].Sequence]
		if uOK {
			evi.Peptides[i].IsUnique = true
		} else {
			evi.Peptides[i].IsUnique = false
		}
	}
}

// UpdateIonModCount counts how many times each ion is observed modified and not modified
func (evi *Evidence) UpdateIonModCount() {

	// recreate the ion list from the main report object
	var AllIons = make(map[id.IonFormType]struct{})
	var ModIons = make(map[id.IonFormType]int)
	var UnModIons = make(map[id.IonFormType]int)

	for i := 0; i < len(evi.Ions); i++ {
		AllIons[evi.Ions[i].IonForm()] = struct{}{}
		ModIons[evi.Ions[i].IonForm()] = 0
		UnModIons[evi.Ions[i].IonForm()] = 0
	}

	// range over PSMs looking for modified and not modified evidences
	// if they exist on the ions map, get the numbers
	for i := 0; i < len(evi.PSM); i++ {

		// check the map
		_, ok := AllIons[evi.PSM[i].IonForm()]
		if ok {

			if evi.PSM[i].Massdiff >= -0.99 && evi.PSM[i].Massdiff <= 0.99 {
				UnModIons[evi.PSM[i].IonForm()]++
			} else {
				ModIons[evi.PSM[i].IonForm()]++
			}

		}
	}
}

// SyncPSMToProteins forces the synchronization between the filtered proteins, and the remaining structures.
func (evi *Evidence) SyncPSMToProteins(decoy string) {

	var totalSpc = make(map[string][]id.SpectrumType, len(evi.PSM))
	var uniqueSpc = make(map[string][]id.SpectrumType, len(evi.PSM))
	var razorSpc = make(map[string][]id.SpectrumType, len(evi.PSM))

	var totalPeptides = make(map[string][]string, len(evi.PSM))
	var uniquePeptides = make(map[string][]string, len(evi.PSM))
	var razorPeptides = make(map[string][]string, len(evi.PSM))

	var proteinIndex = make(map[string]struct{})

	for i := 0; i < len(evi.Proteins); i++ {
		proteinIndex[evi.Proteins[i].PartHeader] = struct{}{}
	}

	for i := 0; i < len(evi.PSM); i++ {

		// Total
		totalSpc[evi.PSM[i].Protein] = append(totalSpc[evi.PSM[i].Protein], evi.PSM[i].SpectrumFileName())
		totalPeptides[evi.PSM[i].Protein] = append(totalPeptides[evi.PSM[i].Protein], evi.PSM[i].Peptide)

		for j := range evi.PSM[i].MappedProteins {
			totalSpc[j] = append(totalSpc[j], evi.PSM[i].SpectrumFileName())
			totalPeptides[j] = append(totalPeptides[j], evi.PSM[i].Peptide)
		}

		if evi.PSM[i].IsUnique {
			uniqueSpc[evi.PSM[i].Protein] = append(uniqueSpc[evi.PSM[i].Protein], evi.PSM[i].SpectrumFileName())
			uniquePeptides[evi.PSM[i].Protein] = append(uniquePeptides[evi.PSM[i].Protein], evi.PSM[i].Peptide)
		}

		if evi.PSM[i].IsURazor {
			razorSpc[evi.PSM[i].Protein] = append(razorSpc[evi.PSM[i].Protein], evi.PSM[i].SpectrumFileName())
			razorPeptides[evi.PSM[i].Protein] = append(razorPeptides[evi.PSM[i].Protein], evi.PSM[i].Peptide)
		}
	}

	for k, v := range totalPeptides {
		totalPeptides[k] = uti.RemoveDuplicateStrings(v)
	}

	for k, v := range uniquePeptides {
		uniquePeptides[k] = uti.RemoveDuplicateStrings(v)
	}

	for k, v := range razorPeptides {
		razorPeptides[k] = uti.RemoveDuplicateStrings(v)
	}

	for i := range evi.Proteins {

		evi.Proteins[i].SupportingSpectra = make(map[id.SpectrumType]int)
		evi.Proteins[i].TotalSpC = 0
		evi.Proteins[i].UniqueSpC = 0
		evi.Proteins[i].URazorSpC = 0
		evi.Proteins[i].TotalPeptides = make(map[string]int)
		evi.Proteins[i].UniquePeptides = make(map[string]int)
		evi.Proteins[i].URazorPeptides = make(map[string]int)

		if v, ok := totalSpc[evi.Proteins[i].PartHeader]; ok {
			evi.Proteins[i].TotalSpC += len(v)
			for _, j := range v {
				evi.Proteins[i].SupportingSpectra[j]++
			}
		}

		if v, ok := totalPeptides[evi.Proteins[i].PartHeader]; ok {
			for _, j := range v {
				evi.Proteins[i].TotalPeptides[j]++
			}
		}

		if v, ok := uniqueSpc[evi.Proteins[i].PartHeader]; ok {
			evi.Proteins[i].UniqueSpC += len(v)
		}

		if v, ok := uniquePeptides[evi.Proteins[i].PartHeader]; ok {
			for _, j := range v {
				evi.Proteins[i].UniquePeptides[j]++
			}
		}

		if v, ok := razorSpc[evi.Proteins[i].PartHeader]; ok {
			evi.Proteins[i].URazorSpC += len(v)
		}

		if v, ok := razorPeptides[evi.Proteins[i].PartHeader]; ok {
			for _, j := range v {
				evi.Proteins[i].URazorPeptides[j]++
			}
		}
	}

	{
		proteinIndex = make(map[string]struct{}, len(evi.Proteins))
		newProteins := make([]int, 0, len(evi.Proteins))
		for idx, i := range evi.Proteins {
			if len(i.SupportingSpectra) > 0 {
				proteinIndex[i.PartHeader] = struct{}{}
				newProteins = append(newProteins, idx)
			}
		}
		for idx, i := range newProteins {
			evi.Proteins[idx] = evi.Proteins[i]
		}
		evi.Proteins = evi.Proteins[:len(newProteins)]
	}
	{
		newPSM := make([]int, 0, len(evi.PSM))
		for idx, i := range evi.PSM {
			if _, ok := proteinIndex[i.Protein]; ok {
				newPSM = append(newPSM, idx)
			}
		}
		for idx, i := range newPSM {
			evi.PSM[idx] = evi.PSM[i]
		}
		evi.PSM = evi.PSM[:len(newPSM)]
	}
	{
		newIons := make([]int, 0, len(evi.Ions))
		for idx, i := range evi.Ions {
			if _, ok := proteinIndex[i.Protein]; ok {
				newIons = append(newIons, idx)
			}
		}
		for idx, i := range newIons {
			evi.Ions[idx] = evi.Ions[i]
		}
		evi.Ions = evi.Ions[:len(newIons)]
	}
	{
		newPeptides := make([]int, 0, len(evi.Peptides))
		for idx, i := range evi.Peptides {
			if _, ok := proteinIndex[i.Protein]; ok {
				newPeptides = append(newPeptides, idx)
			}
		}
		for idx, i := range newPeptides {
			evi.Peptides[idx] = evi.Peptides[i]
		}
		evi.Peptides = evi.Peptides[:len(newPeptides)]
	}
}

// SyncPSMToPeptides forces the synchronization between the filtered peptides, and the remaining structures.
func (evi Evidence) SyncPSMToPeptides(decoy string) Evidence {

	var spectra = make(map[string][]id.SpectrumType)

	for i := 0; i < len(evi.PSM); i++ {
		if !evi.PSM[i].IsDecoy {
			spectra[evi.PSM[i].Peptide] = append(spectra[evi.PSM[i].Peptide], evi.PSM[i].SpectrumFileName())
		}
	}

	for i := range evi.Peptides {

		evi.Peptides[i].Spc = 0
		evi.Peptides[i].Spectra = make(map[id.SpectrumType]uint8)

		if v, ok := spectra[evi.Peptides[i].Sequence]; ok {

			//evi.Peptides[i].IsDecoy = false

			for _, j := range v {
				evi.Peptides[i].Spectra[j]++
			}
			evi.Peptides[i].Spc = len(v)

		}
	}

	return evi
}

// SyncPSMToPeptideIons forces the synchronization between the filtered ions, and the remaining structures.
func (evi Evidence) SyncPSMToPeptideIons(decoy string) Evidence {

	var spectra = make(map[id.IonFormType][]id.SpectrumType)

	for i := 0; i < len(evi.PSM); i++ {
		if !evi.PSM[i].IsDecoy {
			spectra[evi.PSM[i].IonForm()] = append(spectra[evi.PSM[i].IonForm()], evi.PSM[i].SpectrumFileName())
		}
	}

	for i := range evi.Ions {

		evi.Ions[i].Spectra = make(map[id.SpectrumType]int)

		v, ok := spectra[evi.Ions[i].IonForm()]
		if ok {

			//evi.Ions[i].IsDecoy = false

			for _, j := range v {
				evi.Ions[i].Spectra[j]++
			}
		}
	}

	return evi
}

func (evi Evidence) RemoveNonRazorProteinsNotPresentInPsms(decoy string) Evidence {

	var totalProteins = make(map[string]struct{}, len(evi.Proteins))

	for i := 0; i < len(evi.PSM); i++ {
		if evi.PSM[i].IsDecoy {
			continue
		}
		totalProteins[evi.PSM[i].Protein] = struct{}{}
		if len(evi.PSM[i].MappedProteins) > 0 {
			for m := range evi.PSM[i].MappedProteins {
				totalProteins[m] = struct{}{}
			}
		}
	}

	var proteins = make(ProteinEvidenceList, 0, len(evi.Proteins))
	for _, i := range evi.Proteins {
		if !strings.Contains(i.PartHeader, decoy) {
			if _, ok := totalProteins[i.PartHeader]; !ok {
				//fmt.Println("Skipping missing protein:", i.PartHeader)
				continue
			}
		}

		proteins = append(proteins, i)
	}

	evi.Proteins = proteins

	return evi
}

// UpdateLayerswithDatabase will fix the protein and gene assignments based on the database data
func (evi *Evidence) UpdateLayerswithDatabase(dbBin, decoyTag string) {

	type liteRecord struct {
		ID          string
		EntryName   string
		GeneNames   string
		Description string
		Sequence    string
	}
	var recordMap = make(map[string]liteRecord)

	{
		var dtb dat.Base

		if len(dbBin) == 0 {
			dtb.Restore()
		} else {
			dtb.RestoreWithPath(dbBin)
		}

		for _, j := range dtb.Records {
			recordMap[j.PartHeader] = liteRecord{j.ID, j.EntryName, j.GeneNames, strings.TrimSpace(j.ProteinName), j.Sequence}
		}
	}

	type peptideData struct {
		Start    int    // Peptide start position in the protein
		End      int    // Peptide end position in the protein
		Sequence string // Peptide sequence as observed in the protein
		PrevAA   string // The residue before the peptide in the protein
		NextAA   string // The residue after the peptide in the protein
	}
	// keyed on the sequence the search reported, the one the ions and the peptides carry: the
	// PSMs take the sequence as observed in the protein instead, which differs in I and L when the
	// search reported the spelling of another protein, a decoy's for one
	var updatedPeptideData = make(map[string]peptideData)

	replacerIL := strings.NewReplacer("L", "I")
	for i := range evi.PSM {
		searched := evi.PSM[i].Peptide
		rec := recordMap[evi.PSM[i].Protein]
		evi.PSM[i].ProteinID = rec.ID
		evi.PSM[i].EntryName = rec.EntryName
		evi.PSM[i].GeneName = rec.GeneNames
		evi.PSM[i].ProteinDescription = rec.Description

		// ensure the assignment is a decoy
		if strings.HasPrefix(evi.PSM[i].Protein, decoyTag) {
			evi.PSM[i].IsDecoy = true
		}

		// update mapped genes
		for k := range evi.PSM[i].MappedProteins {
			if !strings.Contains(k, decoyTag) {
				evi.PSM[i].MappedGenes[recordMap[k].GeneNames] = struct{}{}
			}
		}

		// The flanking amino acids are added to the peptide, in order to map it properly to the protein
		// by also considering the enzymatic cleavage rules. The extended peptide is then used to find
		// its start and end indices in the protein (mstart, mend). Finally, for reporting the real
		// peptide start and end positions the indices need to be adjusted, taking into account the
		// flanking amino acids that were added to the peptide, as well as the zero-based indexing.
		var adjustStart = 0
		var adjustEnd = 0

		evi.PSM[i].ExtendedPeptide = evi.PSM[i].PrevAA + "." + evi.PSM[i].Peptide + "." + evi.PSM[i].NextAA
		extendedPeptide := replacerIL.Replace(evi.PSM[i].Peptide)
		if evi.PSM[i].PrevAA != "-" && len(evi.PSM[i].PrevAA) == 1 {
			extendedPeptide = replacerIL.Replace(evi.PSM[i].PrevAA) + extendedPeptide
			adjustStart = +2
		}
		if evi.PSM[i].PrevAA == "-" && len(evi.PSM[i].PrevAA) == 1 {
			adjustStart = +1
		}
		if evi.PSM[i].NextAA != "-" && len(evi.PSM[i].NextAA) == 1 {
			extendedPeptide = extendedPeptide + replacerIL.Replace(evi.PSM[i].NextAA)
			adjustEnd = -1
		}

		if len(rec.Sequence) == 0 {
			fmt.Printf("Error: %s is not in the database\n", evi.PSM[i].Protein)
			os.Exit(1)
		}

		// Map the peptide to the protein, update ProteinStart and ProteinEnd positions, replace the
		// peptide and modifiedPeptide sequences with the observed sequence from the protein record
		// to fix a potential I/L mixup issue.
		var sequenceAsObservedInProtein = ""
		// map the flanking aminoacids
		flanks := regexp.MustCompile(`(\w{0,7})` + regexp.QuoteMeta(extendedPeptide) + `(\w{0,7})`)
		f := flanks.FindAllStringSubmatch(replacerIL.Replace(rec.Sequence), -1)
		mstart := strings.Index(replacerIL.Replace(rec.Sequence), extendedPeptide)
		mend := mstart + len(extendedPeptide)
		if mstart != -1 {
			// handle rare cases like repeated amino acids, for example LLLLLLLLLLLLLLLLLLLLLLLGPGWR
			left_flank := f[0][1]
			if len(left_flank) > 1 && strings.Contains(extendedPeptide, left_flank) {
				firstChar := string(extendedPeptide[0])

				if strings.Repeat(firstChar, len(left_flank)) == left_flank {
					// update flanks informtion
					if evi.PSM[i].PrevAA == "-" {
						f[0][1] = ""
						f[0][2] = f[0][0][mstart:len(extendedPeptide)]
					}
				}
			}

			sequenceAsObservedInProtein = rec.Sequence[mstart+adjustStart-1 : mend+adjustEnd]
		} else {
			// mstart = -1 indicates that the protein and the mapped protein were switched during razor assignment, here 8 flanking amino acids are sliced on both sides to keep consistency
			// for the long run, should fix the prevAA and nextAA at the very start when reading data from pep.xml
			extendedPeptide = replacerIL.Replace(evi.PSM[i].Peptide)
			mstart = strings.Index(replacerIL.Replace(rec.Sequence), extendedPeptide)
			mend = mstart + len(extendedPeptide)
			if mstart == -1 && len(rec.Sequence) > 0 {
				fmt.Printf("Error: Peptide '%s' was assigned to %s that is not in the database", evi.PSM[i].Peptide, evi.PSM[i].Protein)
				os.Exit(1)
			}

			sequenceAsObservedInProtein = rec.Sequence[mstart:mend]
			// reset PrevAA, NextAA, and ExtendedPeptide for PSM with protein reassignment occurred
			if mstart > 0 {
				evi.PSM[i].PrevAA = string(rec.Sequence[mstart-1])
			} else {
				evi.PSM[i].PrevAA = "-"
			}
			if mend < len(rec.Sequence) {
				evi.PSM[i].NextAA = string(rec.Sequence[mend])
			} else {
				evi.PSM[i].NextAA = "-"
			}
			evi.PSM[i].ExtendedPeptide = "." + evi.PSM[i].Peptide + "."

			adjustStart = 1 // protein start in 1-based index
			adjustEnd = 0
			flanks = regexp.MustCompile(`(\w{0,8})` + regexp.QuoteMeta(extendedPeptide) + `(\w{0,8})`)
			f = flanks.FindAllStringSubmatch(replacerIL.Replace(rec.Sequence), -1)
		}

		newModifiedPeptide, updateModifiedPeptideErr := updateModifiedSequence(evi.PSM[i].Peptide, evi.PSM[i].ModifiedPeptide, sequenceAsObservedInProtein)
		evi.PSM[i].ProteinStart = mstart + adjustStart
		evi.PSM[i].ProteinEnd = mend + adjustEnd

		var hasILsubstitution bool = false
		if evi.PSM[i].Peptide != sequenceAsObservedInProtein {
			hasILsubstitution = true
		}

		evi.PSM[i].Peptide = sequenceAsObservedInProtein
		if updateModifiedPeptideErr == nil {
			evi.PSM[i].ModifiedPeptide = newModifiedPeptide
		}
		if evi.PSM[i].PTM != nil {
			if !strings.Contains(evi.PSM[i].ExtendedPeptide, evi.PSM[i].Peptide) {
				for k, v := range evi.PSM[i].PTM.LocalizedPTMMassDiff {
					newPTMLocSequence := updatePTMLocalizationSequence(v, evi.PSM[i].Peptide)
					evi.PSM[i].PTM.LocalizedPTMMassDiff[k] = newPTMLocSequence
				}
			}
		}
		updatedPeptideData[searched] = peptideData{evi.PSM[i].ProteinStart, evi.PSM[i].ProteinEnd, sequenceAsObservedInProtein, evi.PSM[i].PrevAA, evi.PSM[i].NextAA}

		if hasILsubstitution {
			evi.PSM[i] = updateAssignedModificationsAndMSFraggerLoc(evi.PSM[i], evi.PSM[i].Peptide)
		}

		var left string
		var right string

		if f != nil {

			match := f[0]

			if len(match) >= 1 && len(match[1]) > 0 {
				leftStart := mstart - len(match[1])
				if leftStart < 0 {
					leftStart = 0
				}
				left = rec.Sequence[leftStart:mstart] // extract flanking sequences from protein to address previous I/L replacement during string matching
			}

			if len(match) >= 2 && len(match[2]) > 0 {
				right = rec.Sequence[mend:(mend + len(match[2]))] // extract flanking sequences from protein to address previous I/L replacement during string matching
			}

			evi.PSM[i].ExtendedPeptide = left + evi.PSM[i].ExtendedPeptide + right
			if !strings.Contains(evi.PSM[i].ExtendedPeptide, evi.PSM[i].Peptide) {
				parts := strings.Split(evi.PSM[i].ExtendedPeptide, ".")
				evi.PSM[i].ExtendedPeptide = parts[0] + "." + evi.PSM[i].Peptide + "." + parts[2]
			}
		}
	}

	for i, ion := range evi.Ions {
		id := ion.Protein
		if ion.IsDecoy {
			id = strings.Replace(id, decoyTag, "", 1)
		}

		rec, ok := recordMap[id]
		if !ok {
			// handle error: record not found in map
			continue
		}

		tmp := &evi.Ions[i]

		tmp.ProteinID = rec.ID
		tmp.EntryName = rec.EntryName
		tmp.GeneName = rec.GeneNames
		tmp.ProteinDescription = rec.Description

		// ensure the assignment is a decoy
		if strings.HasPrefix(evi.Ions[i].Protein, decoyTag) {
			evi.Ions[i].IsDecoy = true
		}

		// update mapped genes
		for k := range ion.MappedProteins {
			if strings.Contains(k, decoyTag) {
				continue
			}

			geneName := recordMap[k].GeneNames
			tmp.MappedGenes[geneName] = struct{}{}
		}

		// update start and end positions, flanking residues, sequence and modified sequence with the
		// values the PSMs took from the protein they are reported on; an ion with no PSM keeps its own
		if peptideData, ok := updatedPeptideData[evi.Ions[i].Sequence]; ok {
			tmp.ProteinStart, tmp.ProteinEnd = peptideData.Start, peptideData.End
			tmp.PrevAA, tmp.NextAA = peptideData.PrevAA, peptideData.NextAA
			newModifiedSequence, updateModifiedSequenceErr := updateModifiedSequence(tmp.Sequence, tmp.ModifiedSequence, peptideData.Sequence)
			if tmp.Sequence != peptideData.Sequence {
				tmp.Modifications.IndexSlice, _ = respellVariableModifications(tmp.Modifications.IndexSlice, peptideData.Sequence)
			}
			tmp.Sequence = peptideData.Sequence
			if updateModifiedSequenceErr == nil {
				tmp.ModifiedSequence = newModifiedSequence
			}
		}
	}

	for i := range evi.Peptides {

		id := evi.Peptides[i].Protein
		if evi.Peptides[i].IsDecoy {
			id = strings.Replace(id, decoyTag, "", 1)
		}

		rec := recordMap[id]
		evi.Peptides[i].ProteinID = rec.ID
		evi.Peptides[i].EntryName = rec.EntryName
		evi.Peptides[i].GeneName = rec.GeneNames
		evi.Peptides[i].ProteinDescription = rec.Description

		// ensure the assignment is a decoy
		if strings.HasPrefix(evi.Peptides[i].Protein, decoyTag) {
			evi.Peptides[i].IsDecoy = true
		}

		// abacus joins the data sets' peptides to the combined list, which keeps the search's spelling, on it
		if evi.Peptides[i].SearchedSequence == "" {
			evi.Peptides[i].SearchedSequence = evi.Peptides[i].Sequence
		}

		if peptideData, ok := updatedPeptideData[evi.Peptides[i].SearchedSequence]; ok {
			evi.Peptides[i].ProteinStart = peptideData.Start
			evi.Peptides[i].ProteinEnd = peptideData.End
			if evi.Peptides[i].Sequence != peptideData.Sequence {
				evi.Peptides[i].Modifications.IndexSlice, _ = respellVariableModifications(evi.Peptides[i].Modifications.IndexSlice, peptideData.Sequence)
			}
			evi.Peptides[i].Sequence = peptideData.Sequence
			evi.Peptides[i].PrevAA = peptideData.PrevAA
			evi.Peptides[i].NextAA = peptideData.NextAA
		}

		// update mapped genes
		for k := range evi.Peptides[i].MappedProteins {
			if !strings.Contains(k, decoyTag) {
				evi.Peptides[i].MappedGenes[recordMap[k].GeneNames] = struct{}{}
			}
		}
	}

}

// UpdateSupportingSpectra pushes back from PSM to Protein the new supporting spectra from razor results
func (evi *Evidence) UpdateSupportingSpectra() {

	var ptSupSpec = make(map[string][]id.SpectrumType)
	var uniqueSpec = make(map[id.IonFormType][]id.SpectrumType)
	var razorSpec = make(map[id.IonFormType][]id.SpectrumType)

	var totalPeptides = make(map[string][]string)
	var uniquePeptides = make(map[string][]string)
	var razorPeptides = make(map[string][]string)

	for i := 0; i < len(evi.PSM); i++ {

		_, ok := ptSupSpec[evi.PSM[i].Protein]
		if !ok {
			ptSupSpec[evi.PSM[i].Protein] = append(ptSupSpec[evi.PSM[i].Protein], evi.PSM[i].SpectrumFileName())
		}

		if evi.PSM[i].IsUnique {
			_, ok := uniqueSpec[evi.PSM[i].IonForm()]
			if !ok {
				uniqueSpec[evi.PSM[i].IonForm()] = append(uniqueSpec[evi.PSM[i].IonForm()], evi.PSM[i].SpectrumFileName())
			}
		}

		if evi.PSM[i].IsURazor {
			_, ok := razorSpec[evi.PSM[i].IonForm()]
			if !ok {
				razorSpec[evi.PSM[i].IonForm()] = append(razorSpec[evi.PSM[i].IonForm()], evi.PSM[i].SpectrumFileName())
			}
		}
	}

	for i := 0; i < len(evi.Peptides); i++ {

		totalPeptides[evi.Peptides[i].Protein] = append(totalPeptides[evi.Peptides[i].Protein], evi.Peptides[i].Sequence)
		for j := range evi.Peptides[i].MappedProteins {
			totalPeptides[j] = append(totalPeptides[j], evi.Peptides[i].Sequence)
		}

		if evi.Peptides[i].IsUnique {
			uniquePeptides[evi.Peptides[i].Protein] = append(uniquePeptides[evi.Peptides[i].Protein], evi.Peptides[i].Sequence)
		}

		if evi.Peptides[i].IsURazor {
			razorPeptides[evi.Peptides[i].Protein] = append(razorPeptides[evi.Peptides[i].Protein], evi.Peptides[i].Sequence)
		}
	}

	for k, v := range totalPeptides {
		totalPeptides[k] = uti.RemoveDuplicateStrings(v)
	}

	for k, v := range uniquePeptides {
		uniquePeptides[k] = uti.RemoveDuplicateStrings(v)
	}

	for k, v := range razorPeptides {
		razorPeptides[k] = uti.RemoveDuplicateStrings(v)
	}

	for i := range evi.Proteins {
		for j := range evi.Proteins[i].TotalPeptideIons {

			if len(evi.Proteins[i].TotalPeptideIons[j].Spectra) == 0 {
				delete(evi.Proteins[i].TotalPeptideIons, j)
			}
		}
	}

	for i := range evi.Proteins {

		v, ok := ptSupSpec[evi.Proteins[i].PartHeader]
		if ok {
			for _, j := range v {
				evi.Proteins[i].SupportingSpectra[j] = 0
			}
		}

		for k := range evi.Proteins[i].TotalPeptideIons {

			Up, UOK := uniqueSpec[evi.Proteins[i].TotalPeptideIons[k].IonForm()]
			if UOK && evi.Proteins[i].TotalPeptideIons[k].IsUnique {
				for _, l := range Up {
					evi.Proteins[i].TotalPeptideIons[k].Spectra[l] = 0
				}
			}

			Rp, ROK := razorSpec[evi.Proteins[i].TotalPeptideIons[k].IonForm()]
			if ROK && evi.Proteins[i].TotalPeptideIons[k].IsURazor {
				for _, l := range Rp {
					evi.Proteins[i].TotalPeptideIons[k].Spectra[l] = 0
				}
			}

		}

		vTP, okTP := totalPeptides[evi.Proteins[i].PartHeader]
		if okTP {
			for _, j := range vTP {
				evi.Proteins[i].TotalPeptides[j]++
			}
		}

		vuP, okuP := uniquePeptides[evi.Proteins[i].PartHeader]
		if okuP {
			for _, j := range vuP {
				evi.Proteins[i].UniquePeptides[j]++
			}
		}

		vRP, okRP := razorPeptides[evi.Proteins[i].PartHeader]
		if okRP {
			for _, j := range vRP {
				evi.Proteins[i].URazorPeptides[j]++
			}
		}

	}
}

// UpdatePeptideModCount counts how many times each peptide is observed modified and not modified
func (evi *Evidence) UpdatePeptideModCount() {

	// recreate the ion list from the main report object
	var all = make(map[string]int)
	var mod = make(map[string]int)
	var unmod = make(map[string]int)

	for i := 0; i < len(evi.Peptides); i++ {
		all[evi.Peptides[i].Sequence] = 0
		mod[evi.Peptides[i].Sequence] = 0
		unmod[evi.Peptides[i].Sequence] = 0
	}

	// range over PSMs looking for modified and not modified evidences
	// if they exist on the ions map, get the numbers
	for i := 0; i < len(evi.PSM); i++ {

		_, ok := all[evi.PSM[i].Peptide]
		if ok {

			if evi.PSM[i].Massdiff >= -0.99 && evi.PSM[i].Massdiff <= 0.99 {
				unmod[evi.PSM[i].Peptide]++
			} else {
				mod[evi.PSM[i].Peptide]++
			}

		}
	}

	for i := range evi.Peptides {

		v1, ok1 := unmod[evi.Peptides[i].Sequence]
		if ok1 {
			evi.Peptides[i].UnModifiedObservations = v1
		}

		v2, ok2 := mod[evi.Peptides[i].Sequence]
		if ok2 {
			evi.Peptides[i].ModifiedObservations = v2
		}

	}
}

// CalculateProteinCoverage calcualtes the peptide coverage for each protein
func (evi *Evidence) CalculateProteinCoverage() {

	replacerIL := strings.NewReplacer("L", "I")

	for p := range evi.Proteins {

		var pep []string
		evi.Proteins[p].Coverage = -1

		// the original sequence used as template
		seqA := replacerIL.Replace(evi.Proteins[p].Sequence)

		// the replaced sequence
		seqB := ""

		for i := range evi.Proteins[p].TotalPeptides {
			pep = append(pep, replacerIL.Replace(i))
		}

		if len(pep) > 0 {

			seqB = seqA

			for _, i := range pep {

				re := regexp.MustCompile(i)
				match := re.FindAllStringIndex(seqA, -1)

				for j := 0; j <= len(match)-1; j++ {
					seqB = seqB[:match[j][0]] + string(strings.Repeat("X", len(i))) + seqB[match[j][1]:]
				}
			}

			count := strings.Count(seqB, "X")

			cent := (float64(count) / float64(evi.Proteins[p].Length)) * 100

			evi.Proteins[p].Coverage = float32(cent)

		} else {
			evi.Proteins[p].Coverage = float32(0)
		}
	}
}

// ApplyRazorAssignment propagates the razor assignment to the data
func (evi *Evidence) ApplyRazorAssignment(decoyTag string) {

	var razor raz.RazorMap = make(map[string]raz.RazorCandidate)
	razor.Restore(false)

	for i := range evi.PSM {
		v, ok := razor[evi.PSM[i].Peptide]
		if ok {

			if evi.PSM[i].IsUnique {
				evi.PSM[i].IsURazor = true
			}

			if len(v.MappedProtein) == 0 {

				evi.PSM[i].IsURazor = false

			} else {

				evi.PSM[i].IsURazor = true

				evi.PSM[i].MappedProteins[evi.PSM[i].Protein] = evi.PSM[i].PrevAA + "#" + evi.PSM[i].NextAA

				// TODO recover prev-next
				altPrt := evi.PSM[i].MappedProteins[v.MappedProtein]
				prevNext := strings.Split(altPrt, "#")

				delete(evi.PSM[i].MappedProteins, v.MappedProtein)

				evi.PSM[i].Protein = v.MappedProtein

				// to avoid decoys
				if len(prevNext) > 1 {
					evi.PSM[i].PrevAA = prevNext[0]
					evi.PSM[i].NextAA = prevNext[1]
				}

			}
		}

		if strings.HasPrefix(evi.PSM[i].Protein, decoyTag) {
			evi.PSM[i].IsDecoy = true
		}
	}

	for i := range evi.Ions {

		v, ok := razor[evi.Ions[i].Sequence]

		if ok {

			if evi.Ions[i].IsUnique {
				evi.Ions[i].IsURazor = true
			}

			if len(v.MappedProtein) == 0 {

				evi.Ions[i].IsURazor = false

			} else {

				evi.Ions[i].IsURazor = true

				evi.Ions[i].MappedProteins[evi.Ions[i].Protein]++
				delete(evi.Ions[i].MappedProteins, v.MappedProtein)
				evi.Ions[i].Protein = v.MappedProtein

			}
		}

		if strings.HasPrefix(evi.Ions[i].Protein, decoyTag) {
			evi.Ions[i].IsDecoy = true
		}
	}

	for i := range evi.Peptides {

		v, ok := razor[evi.Peptides[i].Sequence]

		if ok {

			if evi.Peptides[i].IsUnique {
				evi.Peptides[i].IsURazor = true
			}

			if len(v.MappedProtein) == 0 {

				evi.Peptides[i].IsURazor = false

			} else {

				evi.Peptides[i].IsURazor = true

				evi.Peptides[i].MappedProteins[evi.Peptides[i].Protein]++
				delete(evi.Peptides[i].MappedProteins, v.MappedProtein)
				evi.Peptides[i].Protein = v.MappedProtein

			}
		}

		if strings.HasPrefix(evi.Peptides[i].Protein, decoyTag) {
			evi.Peptides[i].IsDecoy = true
		}
	}
}

// Replaces the amino acid sequence of a modified sequence with the updated sequence
// Used to fix I and L amino acids being mixed up in modified sequences after using PromoteProteinIDs()
// Returns an empty string when the modifiedOriginalSequence is an empty string
func updateModifiedSequence(originalSequence string, modifiedOriginalSequence string, updatedSequence string) (string, error) {
	// test that the original sequence has the same length as updated sequence, otherwise return an error
	if len(originalSequence) != len(updatedSequence) {
		return "", errors.New("originalSequence and updatedSequence must have the same length")
	}

	// Find positions of modification tags, i.e. all pairs of "[" and "]" along with their modification strings
	var modPositions []int
	var modificationTags []string
	for i := 0; i < len(modifiedOriginalSequence); i++ {
		if modifiedOriginalSequence[i] == '[' {
			start := i
			for j := i; j < len(modifiedOriginalSequence); j++ {
				if modifiedOriginalSequence[j] == ']' {
					modPositions = append(modPositions, start)
					modificationTags = append(modificationTags, modifiedOriginalSequence[start:j+1])
					i = j
					break
				}
			}
		}
	}

	// Remove all pairs of "[" and "]" along with their modification string
	modifiedSequenceWithoutModTags := modifiedOriginalSequence
	for _, content := range modificationTags {
		modifiedSequenceWithoutModTags = strings.Replace(modifiedSequenceWithoutModTags, content, "", 1)
	}

	// Replace originalSequence with updatedSequence
	observedModifiedSequence := strings.Replace(modifiedSequenceWithoutModTags, originalSequence, updatedSequence, 1)

	// Add the modification tags back at the right modPositions
	for i, pos := range modPositions {
		observedModifiedSequence = observedModifiedSequence[:pos] + modificationTags[i] + observedModifiedSequence[pos:]
	}

	return observedModifiedSequence, nil
}

func updatePTMLocalizationSequence(ptmLocalizationSequence string, updatedSequence string) string {
	newPtmLocalization := []rune(ptmLocalizationSequence)
	seqIndex := 0 // track position in the peptide sequence
	for i := range newPtmLocalization {
		if unicode.IsLetter(newPtmLocalization[i]) && unicode.IsUpper(newPtmLocalization[i]) { // replace letter characters only and distinguish N-term modification (lowercase n)
			newPtmLocalization[i] = rune(updatedSequence[seqIndex])
			seqIndex++
			if seqIndex >= len(updatedSequence) {
				break
			}
		}
	}
	//fmt.Println(updatedSequence, ptmLocalizationSequence, string(newPtmLocalization))
	return string(newPtmLocalization)
}

func updateAssignedModificationsAndMSFraggerLoc(eviPSMi PSMEvidence, peptideSequence string) PSMEvidence {

	var posAaMap map[int]string
	eviPSMi.Modifications.IndexSlice, posAaMap = respellVariableModifications(eviPSMi.Modifications.IndexSlice, peptideSequence)

	if len(posAaMap) > 0 && eviPSMi.MSFraggerLoc != nil {
		msfragLoc := eviPSMi.MSFraggerLoc

		re := regexp.MustCompile(`\d+$`)
		bestPos, _ := strconv.Atoi(re.FindString(msfragLoc.BestPositions))

		for pos, newAA := range posAaMap {
			locPeptide := msfragLoc.LocalizationPeptide
			msfragLoc.LocalizationPeptide = locPeptide[:pos-1] + strings.ToLower(newAA) + locPeptide[pos-1+len(newAA):]

			msfragLoc.PositionScores = updateMSFraggerLocScores(msfragLoc.PositionScores, pos-1, newAA)
			msfragLoc.ShiftedOnlyScores = updateMSFraggerLocScores(msfragLoc.ShiftedOnlyScores, pos-1, newAA)
			msfragLoc.ShiftedOnlyIons = updateMSFraggerLocScores(msfragLoc.ShiftedOnlyIons, pos-1, newAA)

			if bestPos == pos {
				msfragLoc.BestPositions = fmt.Sprintf("%s%d", newAA, pos)
			}
		}

		eviPSMi.MSFraggerLoc = msfragLoc
	}

	return eviPSMi
}

// respellVariableModifications gives each variable modification on a residue the residue that
// peptideSequence, the peptide as respelled in I and L, holds at its position, and returns the
// modifications and the positions whose residue changed, with the new residue
func respellVariableModifications(modifications []mod.Modification, peptideSequence string) ([]mod.Modification, map[int]string) {

	var respelled []mod.Modification
	posAaMap := make(map[int]string)

	for _, modInfo := range modifications {

		aa := modInfo.AminoAcid
		pos := modInfo.Position

		if modInfo.Variable && len(aa) == 1 && pos > 0 && pos <= len(peptideSequence) && strings.HasPrefix(modInfo.Index, aa) {
			newAA := peptideSequence[pos-1 : pos]

			if newAA != aa {
				modInfo.AminoAcid = newAA
				modInfo.Index = newAA + modInfo.Index[1:]
				posAaMap[pos] = newAA
			}
		}

		respelled = append(respelled, modInfo)
	}

	return respelled, posAaMap
}

func updateMSFraggerLocScores(scoreSeq string, pos int, newAA string) string {

	blocks := strings.Split(scoreSeq, ")")

	for i := range blocks {
		if blocks[i] == "" {
			continue
		}
		blocks[i] += ")"
	}

	if pos < len(blocks) {
		block := blocks[pos]
		if len(block) > 1 {
			blocks[pos] = newAA + block[1:]
		}
	}

	newScoreSeq := strings.Join(blocks, "")

	return newScoreSeq
}
