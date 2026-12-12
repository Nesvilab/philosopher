package rep

import (
	"bufio"
	"errors"
	"fmt"
	"io"
	"math"
	"os"
	"path"
	"path/filepath"
	"sort"
	"strconv"
	"strings"

	"github.com/Nesvilab/philosopher/lib/cla"
	"github.com/Nesvilab/philosopher/lib/id"
	"github.com/Nesvilab/philosopher/lib/mod"
	"github.com/Nesvilab/philosopher/lib/msg"
)

// AssemblePeptideReport builds the peptide report from the filtered peptides, pep, and the PSMs
// of the evidence. pep holds one entry per sequence, the PSM the peptide FDR scored it on. (With
// --inference and no protXML, filter hands the PSM list over as pep instead, one entry per PSM,
// as it always has.)
func (evi *Evidence) AssemblePeptideReport(pep id.PepIDList, decoyTag string) {

	var pepSeqMap = make(map[string]bool) //is this a decoy
	var pepCSMap = make(map[string][]uint8)
	var pepProt = make(map[string]string)
	var mappedGenes = make(map[string][]string)
	var mappedProts = make(map[string][]string)
	var pepInt = make(map[string]float64)
	var bestProb = make(map[string]float64)
	var bestQvalue = make(map[string]float64)
	var prevAA = make(map[string]string)
	var nextAA = make(map[string]string)
	var spectra = make(map[string][]id.SpectrumType)
	var pepMods = make(map[string][]mod.Modification)

	// the Class of a peptide is the group the group FDR filed it under, the group of the entry
	// the peptide FDR scored it on, its best PSM. The PSMs below would not tell: the last one
	// seen could be a form of the sequence in any other group. (With the sequential filter that
	// PSM may have failed the PSM FDR of its group, and the sequence been reported on another
	// form that passed in its own.) Should pep hold several entries of a sequence, the best one,
	// in the order the filter sorts them, gives the group
	var scored = make(map[string]*id.PeptideIdentification)

	for idx, i := range pep {
		pepSeqMap[i.Peptide] = cla.IsDecoyPSM(i, decoyTag)
		if best, ok := scored[i.Peptide]; !ok || ranksBefore(&pep[idx], best) {
			scored[i.Peptide] = &pep[idx]
		}
	}

	for _, i := range evi.PSM {

		if _, ok := pepSeqMap[i.Peptide]; ok {

			pepCSMap[i.Peptide] = append(pepCSMap[i.Peptide], i.AssumedCharge)
			spectra[i.Peptide] = append(spectra[i.Peptide], i.SpectrumFileName())
			pepProt[i.Peptide] = i.Protein
			prevAA[i.Peptide] = i.PrevAA
			nextAA[i.Peptide] = i.NextAA

			if i.Intensity > pepInt[i.Peptide] {
				pepInt[i.Peptide] = i.Intensity
			}

			for j := range i.MappedProteins {
				mappedProts[i.Peptide] = append(mappedProts[i.Peptide], j)
			}

			for j := range i.MappedGenes {
				mappedGenes[i.Peptide] = append(mappedGenes[i.Peptide], j)
			}

			pepMods[i.Peptide] = append(pepMods[i.Peptide], i.Modifications.IndexSlice...)

			// for _, j := range i.Modifications.IndexSlice {
			// 	pepMods[i.Peptide] = append(pepMods[i.Peptide], j)
			// }

		}

		if i.Probability > bestProb[i.Peptide] {
			bestProb[i.Peptide] = i.Probability
			bestQvalue[i.Peptide] = i.PeptideQvalue
		}

	}

	evi.Peptides = make(PeptideEvidenceList, len(pepSeqMap))
	idx := 0
	for k, v := range pepSeqMap {

		pep := &evi.Peptides[idx]
		idx++

		pep.Spectra = make(map[id.SpectrumType]uint8)
		pep.ChargeState = make(map[uint8]uint8)
		pep.MappedGenes = make(map[string]struct{})
		pep.MappedProteins = make(map[string]int)

		pep.Sequence = k

		pep.Probability = bestProb[k]
		pep.Qvalue = bestQvalue[k]

		pep.PrevAA = prevAA[k]
		pep.NextAA = nextAA[k]
		pep.Class = scored[k].Class

		for _, i := range spectra[k] {
			pep.Spectra[i] = 0
		}

		for _, i := range pepCSMap[k] {
			pep.ChargeState[i] = 0
		}

		for _, i := range mappedGenes[k] {
			pep.MappedGenes[i] = struct{}{}
		}

		for _, i := range mappedProts[k] {
			pep.MappedProteins[i] = 0
		}

		d, ok := pepProt[k]
		if ok {
			pep.Protein = d
		}

		pepModificationsIndex := make(map[string]mod.Modification)
		if mods, ok := pepMods[pep.Sequence]; ok {
			for _, j := range mods {
				_, okMod := pepModificationsIndex[j.Index]
				if !okMod {
					pepModificationsIndex[j.Index] = j
				}
			}
		}
		if len(pepModificationsIndex) != 0 {
			pep.Modifications = mod.Modifications{Index: pepModificationsIndex}.ToSlice()
		}
		// is this a decoy ?
		pep.IsDecoy = v

	}

	sort.Sort(evi.Peptides)

}

// ranksBefore says whether a comes before b in the order the filter sorts the PSMs of a peptide
// in: the higher Probability first, then the lower Expectation, a NaN counting as the worst, then
// the spectrum
func ranksBefore(a, b *id.PeptideIdentification) bool {

	if a.Probability != b.Probability {
		return a.Probability > b.Probability
	}

	if ea, eb := expectationForTies(a), expectationForTies(b); ea != eb {
		return ea < eb
	}

	return a.SpectrumFileName().Compare(b.SpectrumFileName()) < 0
}

// expectationForTies is the Expectation ranksBefore breaks ties on, a NaN taken as +Inf, as the
// filter takes it
func expectationForTies(i *id.PeptideIdentification) float64 {

	if math.IsNaN(i.Expectation) {
		return math.Inf(1)
	}

	return i.Expectation
}

// PeptideReport report consist on ion reporting
func (evi PeptideEvidenceList) PeptideReport(workspace, brand, decoyTag string, channels int, hasDecoys, hasLabels, hasPrefix, removeContam bool) {

	var header string
	var output string

	if hasPrefix {
		output = fmt.Sprintf("%s%s%s_peptide.tsv", workspace, string(filepath.Separator), path.Base(workspace))
	} else {
		output = fmt.Sprintf("%s%speptide.tsv", workspace, string(filepath.Separator))
	}

	file, e := os.Create(output)
	bw := bufio.NewWriter(file)
	if e != nil {
		msg.WriteFile(errors.New("peptide output file"), "error")
	}
	defer file.Close()
	defer bw.Flush()

	// building the printing set tat may or not contain decoys
	var printSet []*PeptideEvidence
	for idx, i := range evi {

		if strings.HasPrefix(i.Protein, "contam_") || strings.HasPrefix(i.Protein, "Cont_") || strings.HasPrefix(i.Protein, "rev_contam_") {
			evi[idx].IsContaminant = true
			if removeContam {
				continue
			}
		}

		if !hasDecoys {
			if !i.IsDecoy {
				printSet = append(printSet, &evi[idx])
			}
		} else {
			printSet = append(printSet, &evi[idx])
		}
	}

	header = "Peptide\tPrev AA\tNext AA\tPeptide Length\tProtein Start\tProtein End\tClass\tCharges\tProbability\tQvalue\tSpectral Count\tIntensity\tAssigned Modifications\tObserved Modifications\tIs Decoy\tIs Contaminant\tProtein\tProtein ID\tEntry Name\tGene\tProtein Description\tMapped Genes\tMapped Proteins"

	var headerIndex int
	for i := range printSet {
		if printSet[i].Labels != nil && len(printSet[i].Labels.Channel1.CustomName) > 0 {
			headerIndex = i
			break
		}
	}

	if brand == "tmt" {
		switch channels {
		case 6:
			header = fmt.Sprintf("%s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s",
				header,
				printSet[headerIndex].Labels.Channel1.CustomName,
				printSet[headerIndex].Labels.Channel2.CustomName,
				printSet[headerIndex].Labels.Channel5.CustomName,
				printSet[headerIndex].Labels.Channel6.CustomName,
				printSet[headerIndex].Labels.Channel9.CustomName,
				printSet[headerIndex].Labels.Channel10.CustomName,
			)
		case 10:
			header = fmt.Sprintf("%s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s",
				header,
				printSet[headerIndex].Labels.Channel1.CustomName,
				printSet[headerIndex].Labels.Channel2.CustomName,
				printSet[headerIndex].Labels.Channel3.CustomName,
				printSet[headerIndex].Labels.Channel4.CustomName,
				printSet[headerIndex].Labels.Channel5.CustomName,
				printSet[headerIndex].Labels.Channel6.CustomName,
				printSet[headerIndex].Labels.Channel7.CustomName,
				printSet[headerIndex].Labels.Channel8.CustomName,
				printSet[headerIndex].Labels.Channel9.CustomName,
				printSet[headerIndex].Labels.Channel10.CustomName,
			)
		case 11:
			header = fmt.Sprintf("%s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s",
				header,
				printSet[headerIndex].Labels.Channel1.CustomName,
				printSet[headerIndex].Labels.Channel2.CustomName,
				printSet[headerIndex].Labels.Channel3.CustomName,
				printSet[headerIndex].Labels.Channel4.CustomName,
				printSet[headerIndex].Labels.Channel5.CustomName,
				printSet[headerIndex].Labels.Channel6.CustomName,
				printSet[headerIndex].Labels.Channel7.CustomName,
				printSet[headerIndex].Labels.Channel8.CustomName,
				printSet[headerIndex].Labels.Channel9.CustomName,
				printSet[headerIndex].Labels.Channel10.CustomName,
				printSet[headerIndex].Labels.Channel11.CustomName,
			)
		case 16:
			header = fmt.Sprintf("%s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s",
				header,
				printSet[headerIndex].Labels.Channel1.CustomName,
				printSet[headerIndex].Labels.Channel2.CustomName,
				printSet[headerIndex].Labels.Channel3.CustomName,
				printSet[headerIndex].Labels.Channel4.CustomName,
				printSet[headerIndex].Labels.Channel5.CustomName,
				printSet[headerIndex].Labels.Channel6.CustomName,
				printSet[headerIndex].Labels.Channel7.CustomName,
				printSet[headerIndex].Labels.Channel8.CustomName,
				printSet[headerIndex].Labels.Channel9.CustomName,
				printSet[headerIndex].Labels.Channel10.CustomName,
				printSet[headerIndex].Labels.Channel11.CustomName,
				printSet[headerIndex].Labels.Channel12.CustomName,
				printSet[headerIndex].Labels.Channel13.CustomName,
				printSet[headerIndex].Labels.Channel14.CustomName,
				printSet[headerIndex].Labels.Channel15.CustomName,
				printSet[headerIndex].Labels.Channel16.CustomName,
			)
		case 18:
			header = fmt.Sprintf("%s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s",
				header,
				printSet[headerIndex].Labels.Channel1.CustomName,
				printSet[headerIndex].Labels.Channel2.CustomName,
				printSet[headerIndex].Labels.Channel3.CustomName,
				printSet[headerIndex].Labels.Channel4.CustomName,
				printSet[headerIndex].Labels.Channel5.CustomName,
				printSet[headerIndex].Labels.Channel6.CustomName,
				printSet[headerIndex].Labels.Channel7.CustomName,
				printSet[headerIndex].Labels.Channel8.CustomName,
				printSet[headerIndex].Labels.Channel9.CustomName,
				printSet[headerIndex].Labels.Channel10.CustomName,
				printSet[headerIndex].Labels.Channel11.CustomName,
				printSet[headerIndex].Labels.Channel12.CustomName,
				printSet[headerIndex].Labels.Channel13.CustomName,
				printSet[headerIndex].Labels.Channel14.CustomName,
				printSet[headerIndex].Labels.Channel15.CustomName,
				printSet[headerIndex].Labels.Channel16.CustomName,
				printSet[headerIndex].Labels.Channel17.CustomName,
				printSet[headerIndex].Labels.Channel18.CustomName,
			)
		default:
			header += ""
		}
	} else if brand == "itraq" {
		switch channels {
		case 4:
			header = fmt.Sprintf("%s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s",
				header,
				printSet[headerIndex].Labels.Channel1.CustomName,
				printSet[headerIndex].Labels.Channel2.CustomName,
				printSet[headerIndex].Labels.Channel3.CustomName,
				printSet[headerIndex].Labels.Channel4.CustomName,
			)
		case 8:
			header = fmt.Sprintf("%s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s",
				header,
				printSet[headerIndex].Labels.Channel1.CustomName,
				printSet[headerIndex].Labels.Channel2.CustomName,
				printSet[headerIndex].Labels.Channel3.CustomName,
				printSet[headerIndex].Labels.Channel4.CustomName,
				printSet[headerIndex].Labels.Channel5.CustomName,
				printSet[headerIndex].Labels.Channel6.CustomName,
				printSet[headerIndex].Labels.Channel7.CustomName,
				printSet[headerIndex].Labels.Channel8.CustomName,
			)
		default:
			header += ""
		}
	} else if brand == "sclip" {
		header = fmt.Sprintf("%s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s",
			header,
			printSet[headerIndex].Labels.Channel1.CustomName,
			printSet[headerIndex].Labels.Channel2.CustomName,
			printSet[headerIndex].Labels.Channel3.CustomName,
			printSet[headerIndex].Labels.Channel4.CustomName,
			printSet[headerIndex].Labels.Channel5.CustomName,
			printSet[headerIndex].Labels.Channel6.CustomName,
		)
	} else if brand == "ibt" {
		header = fmt.Sprintf("%s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s",
			header,
			printSet[headerIndex].Labels.Channel1.CustomName,
			printSet[headerIndex].Labels.Channel2.CustomName,
			printSet[headerIndex].Labels.Channel3.CustomName,
			printSet[headerIndex].Labels.Channel4.CustomName,
			printSet[headerIndex].Labels.Channel5.CustomName,
			printSet[headerIndex].Labels.Channel6.CustomName,
			printSet[headerIndex].Labels.Channel7.CustomName,
			printSet[headerIndex].Labels.Channel8.CustomName,
			printSet[headerIndex].Labels.Channel9.CustomName,
			printSet[headerIndex].Labels.Channel10.CustomName,
			printSet[headerIndex].Labels.Channel11.CustomName,
			printSet[headerIndex].Labels.Channel12.CustomName,
			printSet[headerIndex].Labels.Channel13.CustomName,
			printSet[headerIndex].Labels.Channel14.CustomName,
			printSet[headerIndex].Labels.Channel15.CustomName,
			printSet[headerIndex].Labels.Channel16.CustomName,
		)
	} else if brand == "xtag" {
		header = fmt.Sprintf("%s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s",
			header,
			printSet[headerIndex].Labels.Channel1.CustomName,
			printSet[headerIndex].Labels.Channel2.CustomName,
			printSet[headerIndex].Labels.Channel3.CustomName,
			printSet[headerIndex].Labels.Channel4.CustomName,
			printSet[headerIndex].Labels.Channel5.CustomName,
			printSet[headerIndex].Labels.Channel6.CustomName,
			printSet[headerIndex].Labels.Channel7.CustomName,
			printSet[headerIndex].Labels.Channel8.CustomName,
			printSet[headerIndex].Labels.Channel9.CustomName,
			printSet[headerIndex].Labels.Channel10.CustomName,
			printSet[headerIndex].Labels.Channel11.CustomName,
			printSet[headerIndex].Labels.Channel12.CustomName,
			printSet[headerIndex].Labels.Channel13.CustomName,
			printSet[headerIndex].Labels.Channel14.CustomName,
			printSet[headerIndex].Labels.Channel15.CustomName,
			printSet[headerIndex].Labels.Channel16.CustomName,
			printSet[headerIndex].Labels.Channel17.CustomName,
			printSet[headerIndex].Labels.Channel18.CustomName,
			printSet[headerIndex].Labels.Channel19.CustomName,
			printSet[headerIndex].Labels.Channel20.CustomName,
			printSet[headerIndex].Labels.Channel21.CustomName,
			printSet[headerIndex].Labels.Channel22.CustomName,
			printSet[headerIndex].Labels.Channel23.CustomName,
			printSet[headerIndex].Labels.Channel24.CustomName,
			printSet[headerIndex].Labels.Channel25.CustomName,
			printSet[headerIndex].Labels.Channel26.CustomName,
			printSet[headerIndex].Labels.Channel27.CustomName,
			printSet[headerIndex].Labels.Channel28.CustomName,
			printSet[headerIndex].Labels.Channel29.CustomName,
			printSet[headerIndex].Labels.Channel30.CustomName,
			printSet[headerIndex].Labels.Channel31.CustomName,
			printSet[headerIndex].Labels.Channel32.CustomName,
		)
	} else if brand == "xtag2" {

		header += "\tQuan Usage"

		header = fmt.Sprintf("%s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s\tIntensity %s",
			header,
			printSet[headerIndex].Labels.Channel1.CustomName,
			printSet[headerIndex].Labels.Channel2.CustomName,
			printSet[headerIndex].Labels.Channel3.CustomName,
			printSet[headerIndex].Labels.Channel4.CustomName,
			printSet[headerIndex].Labels.Channel5.CustomName,
			printSet[headerIndex].Labels.Channel6.CustomName,
			printSet[headerIndex].Labels.Channel7.CustomName,
			printSet[headerIndex].Labels.Channel8.CustomName,
			printSet[headerIndex].Labels.Channel9.CustomName,
			printSet[headerIndex].Labels.Channel10.CustomName,
			printSet[headerIndex].Labels.Channel11.CustomName,
			printSet[headerIndex].Labels.Channel12.CustomName,
			printSet[headerIndex].Labels.Channel13.CustomName,
			printSet[headerIndex].Labels.Channel14.CustomName,
			printSet[headerIndex].Labels.Channel15.CustomName,
			printSet[headerIndex].Labels.Channel16.CustomName,
			printSet[headerIndex].Labels.Channel17.CustomName,
			printSet[headerIndex].Labels.Channel18.CustomName,
			printSet[headerIndex].Labels.Channel19.CustomName,
			printSet[headerIndex].Labels.Channel20.CustomName,
			printSet[headerIndex].Labels.Channel21.CustomName,
			printSet[headerIndex].Labels.Channel22.CustomName,
			printSet[headerIndex].Labels.Channel23.CustomName,
			printSet[headerIndex].Labels.Channel24.CustomName,
			printSet[headerIndex].Labels.Channel25.CustomName,
			printSet[headerIndex].Labels.Channel26.CustomName,
			printSet[headerIndex].Labels.Channel27.CustomName,
			printSet[headerIndex].Labels.Channel28.CustomName,
			printSet[headerIndex].Labels.Channel29.CustomName,
		)
	}

	header += "\n"

	//_, e = io.WriteString(file, header)
	_, e = io.WriteString(bw, header)
	if e != nil {
		msg.WriteToFile(errors.New("cannot print PSM to file"), "error")
	}

	for _, i := range printSet {

		assL, obs := getModsList(i.Modifications.ToMap().Index)

		var mappedProteins []string
		for j := range i.MappedProteins {
			if j != i.Protein {
				mappedProteins = append(mappedProteins, j)
			}
		}

		var cs []string
		for j := range i.ChargeState {
			cs = append(cs, strconv.Itoa(int(j)))
		}

		var mappedGenes []string
		for j := range i.MappedGenes {
			if j != i.GeneName && len(j) > 0 {
				mappedGenes = append(mappedGenes, j)
			}
		}

		sort.Strings(mappedGenes)
		sort.Strings(mappedProteins)
		sort.Strings(assL)
		sort.Strings(obs)
		sort.Strings(cs)

		// append decoy tags on the gene and proteinID names
		if i.IsDecoy || strings.HasPrefix(i.Protein, decoyTag) {
			i.ProteinID = decoyTag + i.ProteinID
			i.GeneName = decoyTag + i.GeneName
			i.EntryName = decoyTag + i.EntryName
		}

		line := fmt.Sprintf("%s\t%s\t%s\t%d\t%d\t%d\t%s\t%s\t%.4f\t%.14f\t%d\t%f\t%s\t%s\t%t\t%t\t%s\t%s\t%s\t%s\t%s\t%s\t%s",
			i.Sequence,
			string(i.PrevAA),
			string(i.NextAA),
			len(i.Sequence),
			i.ProteinStart,
			i.ProteinEnd,
			i.Class,
			strings.Join(cs, ", "),
			i.Probability,
			i.Qvalue,
			i.Spc,
			i.Intensity,
			strings.Join(assL, ", "),
			strings.Join(obs, ", "),
			i.IsDecoy,
			i.IsContaminant,
			i.Protein,
			i.ProteinID,
			i.EntryName,
			i.GeneName,
			i.ProteinDescription,
			strings.Join(mappedGenes, ", "),
			strings.Join(mappedProteins, ", "),
		)

		if brand == "tmt" {
			switch channels {
			case 6:
				line = fmt.Sprintf("%s\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f",
					line,
					i.Labels.Channel1.Intensity,
					i.Labels.Channel2.Intensity,
					i.Labels.Channel5.Intensity,
					i.Labels.Channel6.Intensity,
					i.Labels.Channel9.Intensity,
					i.Labels.Channel10.Intensity,
				)
			case 10:
				line = fmt.Sprintf("%s\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f",
					line,
					i.Labels.Channel1.Intensity,
					i.Labels.Channel2.Intensity,
					i.Labels.Channel3.Intensity,
					i.Labels.Channel4.Intensity,
					i.Labels.Channel5.Intensity,
					i.Labels.Channel6.Intensity,
					i.Labels.Channel7.Intensity,
					i.Labels.Channel8.Intensity,
					i.Labels.Channel9.Intensity,
					i.Labels.Channel10.Intensity,
				)
			case 11:
				line = fmt.Sprintf("%s\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f",
					line,
					i.Labels.Channel1.Intensity,
					i.Labels.Channel2.Intensity,
					i.Labels.Channel3.Intensity,
					i.Labels.Channel4.Intensity,
					i.Labels.Channel5.Intensity,
					i.Labels.Channel6.Intensity,
					i.Labels.Channel7.Intensity,
					i.Labels.Channel8.Intensity,
					i.Labels.Channel9.Intensity,
					i.Labels.Channel10.Intensity,
					i.Labels.Channel11.Intensity,
				)
			case 16:
				line = fmt.Sprintf("%s\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f",
					line,
					i.Labels.Channel1.Intensity,
					i.Labels.Channel2.Intensity,
					i.Labels.Channel3.Intensity,
					i.Labels.Channel4.Intensity,
					i.Labels.Channel5.Intensity,
					i.Labels.Channel6.Intensity,
					i.Labels.Channel7.Intensity,
					i.Labels.Channel8.Intensity,
					i.Labels.Channel9.Intensity,
					i.Labels.Channel10.Intensity,
					i.Labels.Channel11.Intensity,
					i.Labels.Channel12.Intensity,
					i.Labels.Channel13.Intensity,
					i.Labels.Channel14.Intensity,
					i.Labels.Channel15.Intensity,
					i.Labels.Channel16.Intensity,
				)
			case 18:
				line = fmt.Sprintf("%s\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f",
					line,
					i.Labels.Channel1.Intensity,
					i.Labels.Channel2.Intensity,
					i.Labels.Channel3.Intensity,
					i.Labels.Channel4.Intensity,
					i.Labels.Channel5.Intensity,
					i.Labels.Channel6.Intensity,
					i.Labels.Channel7.Intensity,
					i.Labels.Channel8.Intensity,
					i.Labels.Channel9.Intensity,
					i.Labels.Channel10.Intensity,
					i.Labels.Channel11.Intensity,
					i.Labels.Channel12.Intensity,
					i.Labels.Channel13.Intensity,
					i.Labels.Channel14.Intensity,
					i.Labels.Channel15.Intensity,
					i.Labels.Channel16.Intensity,
					i.Labels.Channel17.Intensity,
					i.Labels.Channel18.Intensity,
				)
			default:
				header += ""
			}
		} else if brand == "itraq" {
			switch channels {
			case 4:
				line = fmt.Sprintf("%s\t%.4f\t%.4f\t%.4f\t%.4f",
					line,
					i.Labels.Channel1.Intensity,
					i.Labels.Channel2.Intensity,
					i.Labels.Channel3.Intensity,
					i.Labels.Channel4.Intensity,
				)
			case 8:
				line = fmt.Sprintf("%s\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f",
					line,
					i.Labels.Channel1.Intensity,
					i.Labels.Channel2.Intensity,
					i.Labels.Channel3.Intensity,
					i.Labels.Channel4.Intensity,
					i.Labels.Channel5.Intensity,
					i.Labels.Channel6.Intensity,
					i.Labels.Channel7.Intensity,
					i.Labels.Channel8.Intensity,
				)
			default:
				header += ""
			}
		} else if brand == "sclip" {
			line = fmt.Sprintf("%s\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f",
				line,
				i.Labels.Channel1.Intensity,
				i.Labels.Channel2.Intensity,
				i.Labels.Channel3.Intensity,
				i.Labels.Channel4.Intensity,
				i.Labels.Channel5.Intensity,
				i.Labels.Channel6.Intensity,
			)
		} else if brand == "ibt" {
			line = fmt.Sprintf("%s\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f",
				line,
				i.Labels.Channel1.Intensity,
				i.Labels.Channel2.Intensity,
				i.Labels.Channel3.Intensity,
				i.Labels.Channel4.Intensity,
				i.Labels.Channel5.Intensity,
				i.Labels.Channel6.Intensity,
				i.Labels.Channel7.Intensity,
				i.Labels.Channel8.Intensity,
				i.Labels.Channel9.Intensity,
				i.Labels.Channel10.Intensity,
				i.Labels.Channel11.Intensity,
				i.Labels.Channel12.Intensity,
				i.Labels.Channel13.Intensity,
				i.Labels.Channel14.Intensity,
				i.Labels.Channel15.Intensity,
				i.Labels.Channel16.Intensity,
			)
		} else if brand == "xtag" {
			line = fmt.Sprintf("%s\t%t\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f",
				line,
				i.Labels.IsUsed,
				i.Labels.Channel1.Intensity,
				i.Labels.Channel2.Intensity,
				i.Labels.Channel3.Intensity,
				i.Labels.Channel4.Intensity,
				i.Labels.Channel5.Intensity,
				i.Labels.Channel6.Intensity,
				i.Labels.Channel7.Intensity,
				i.Labels.Channel8.Intensity,
				i.Labels.Channel9.Intensity,
				i.Labels.Channel10.Intensity,
				i.Labels.Channel11.Intensity,
				i.Labels.Channel12.Intensity,
				i.Labels.Channel13.Intensity,
				i.Labels.Channel14.Intensity,
				i.Labels.Channel15.Intensity,
				i.Labels.Channel16.Intensity,
				i.Labels.Channel17.Intensity,
				i.Labels.Channel18.Intensity,
				i.Labels.Channel19.Intensity,
				i.Labels.Channel20.Intensity,
				i.Labels.Channel21.Intensity,
				i.Labels.Channel22.Intensity,
				i.Labels.Channel23.Intensity,
				i.Labels.Channel24.Intensity,
				i.Labels.Channel25.Intensity,
				i.Labels.Channel26.Intensity,
				i.Labels.Channel27.Intensity,
				i.Labels.Channel28.Intensity,
				i.Labels.Channel29.Intensity,
				i.Labels.Channel30.Intensity,
				i.Labels.Channel31.Intensity,
				i.Labels.Channel32.Intensity,
			)
		} else if brand == "xtag2" {
			line = fmt.Sprintf("%s\t%t\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f",
				line,
				i.Labels.IsUsed,
				i.Labels.Channel1.Intensity,
				i.Labels.Channel2.Intensity,
				i.Labels.Channel3.Intensity,
				i.Labels.Channel4.Intensity,
				i.Labels.Channel5.Intensity,
				i.Labels.Channel6.Intensity,
				i.Labels.Channel7.Intensity,
				i.Labels.Channel8.Intensity,
				i.Labels.Channel9.Intensity,
				i.Labels.Channel10.Intensity,
				i.Labels.Channel11.Intensity,
				i.Labels.Channel12.Intensity,
				i.Labels.Channel13.Intensity,
				i.Labels.Channel14.Intensity,
				i.Labels.Channel15.Intensity,
				i.Labels.Channel16.Intensity,
				i.Labels.Channel17.Intensity,
				i.Labels.Channel18.Intensity,
				i.Labels.Channel19.Intensity,
				i.Labels.Channel20.Intensity,
				i.Labels.Channel21.Intensity,
				i.Labels.Channel22.Intensity,
				i.Labels.Channel23.Intensity,
				i.Labels.Channel24.Intensity,
				i.Labels.Channel25.Intensity,
				i.Labels.Channel26.Intensity,
				i.Labels.Channel27.Intensity,
				i.Labels.Channel28.Intensity,
				i.Labels.Channel29.Intensity,
			)
		}
		line += "\n"

		_, e = io.WriteString(bw, line)
		if e != nil {
			msg.WriteToFile(errors.New("cannot print Peptides to file"), "error")
		}
	}
}
