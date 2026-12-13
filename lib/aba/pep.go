// Package aba (Abacus), peptide level
package aba

import (
	"bufio"
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"sort"
	"strconv"
	"strings"

	"github.com/Nesvilab/philosopher/lib/fil"
	"github.com/Nesvilab/philosopher/lib/id"
	"github.com/Nesvilab/philosopher/lib/met"
	"github.com/Nesvilab/philosopher/lib/mod"
	"github.com/Nesvilab/philosopher/lib/msg"
	"github.com/Nesvilab/philosopher/lib/rep"
	"github.com/Nesvilab/philosopher/lib/sys"
	"github.com/Nesvilab/philosopher/lib/uti"

	"github.com/sirupsen/logrus"
)

// Create peptide combined report
func peptideLevelAbacus(m met.Data, args []string) {

	var names []string
	//var xmlFiles []string
	var datasets = make(map[string]rep.PSMEvidenceList)
	var labels = make(map[string]string)

	// restoring combined file
	logrus.Info("Processing combined file")
	processPeptideCombinedFile(m.Abacus)

	// recover all files
	logrus.Info("Restoring peptide results")

	local, _ := os.Getwd()
	local, _ = filepath.Abs(local)

	for _, i := range args {

		os.Chdir(i)

		// restoring the PSMs
		var evi rep.Evidence
		rep.RestorePSM(&evi.PSM)

		files, _ := os.ReadDir(i)

		// collect interact full file names
		for _, f := range files {

			if strings.Contains(f.Name(), "annotation") {
				var annot = fmt.Sprintf("%s%s%s", i, string(filepath.Separator), f.Name())

				file, e := os.Open(annot)
				if e != nil {
					msg.ReadFile(errors.New("cannot open annotation file"), "fatal")
				}
				defer file.Close()

				scanner := bufio.NewScanner(file)
				for scanner.Scan() {
					names := strings.Fields(scanner.Text())

					if len(names) <= 1 {
						msg.Custom(errors.New("the annotation file looks to be empty"), "error")
					}

					name := i + " " + names[0]
					labels[name] = names[1]
				}

				if e = scanner.Err(); e != nil {
					msg.Custom(errors.New("the annotation file looks to be empty"), "error")
				}
			}

			os.Chdir(local)
		}

		// collect project names
		prjName := i
		if strings.Contains(prjName, string(filepath.Separator)) {
			prjName = strings.Replace(filepath.Base(prjName), string(filepath.Separator), "", -1)
		}

		// unique list and map of datasets
		datasets[prjName] = evi.PSM
		names = append(names, prjName)
	}

	os.Chdir(local)

	sort.Strings(names)

	logrus.Info("collecting data from individual experiments")
	evidences := collectPeptideDatafromExperiments(datasets, m.Abacus.Tag)

	logrus.Info("summarizing the quantification")
	evidences = SummarizeAttributes(evidences, datasets, local)

	os.Chdir(local)

	savePeptideAbacusResult(m.Temp, evidences, datasets, names, m.Abacus.Unique, false, labels)

}

// processPeptideCombinedFile reads and filter the combined peptide report
func processPeptideCombinedFile(a met.Abacus) {

	if _, e := os.Stat("combined.pep.xml"); os.IsNotExist(e) {

		msg.NoParametersFound(errors.New("cannot find the combined.pep.xml file"), "error")

	} else {

		var pep id.PepXML
		pep.DecoyTag = a.Tag

		pepID, _ := id.ReadPepXMLInput("combined.pep.xml", a.Tag, sys.GetTemp(), false)
		//uniqPsms := fil.GetUniquePSMs(pepID)
		uniqPeps := fil.GetUniquePeptides(pepID)

		//filteredPSMs, _ := fil.PepXMLFDRFilter(uniqPsms, 0.01, "PSM", a.Tag)
		filteredPeptides, _ := fil.PepXMLFDRFilter(uniqPeps, 0.01, "Peptide", a.Tag, "test")
		filteredPeptides.Serialize("pep")

	}

}

// collectPeptideDatafromExperiments reads each individual data set peptide output and collects the quantification data to the combined report
func collectPeptideDatafromExperiments(datasets map[string]rep.PSMEvidenceList, decoyTag string) rep.CombinedPeptideEvidenceList {

	var pep id.PepIDList
	pep.Restore("pep")

	var evidences rep.CombinedPeptideEvidenceList

	for _, i := range pep {
		if !strings.HasPrefix(i.Protein, decoyTag) {
			var e rep.CombinedPeptideEvidence

			e.Spc = make(map[string]int)
			e.Intensity = make(map[string]float64)
			e.AssignedMassDiffs = make(map[string]uint8)
			e.ChargeStates = make(map[uint8]uint8)

			e.Sequence = i.Peptide
			e.Protein = i.Protein

			evidences = append(evidences, e)
		}
	}

	return evidences
}

// SummarizeAttributes collects spectral counts and intensities from the individual data sets for the combined peptide report
func SummarizeAttributes(evidences rep.CombinedPeptideEvidenceList, datasets map[string]rep.PSMEvidenceList, local string) rep.CombinedPeptideEvidenceList {

	// the combined list spells a peptide as the search reported it, in combined.pep.xml, and a data
	// set as the protein it is reported on holds it, which can differ in I and L. A combined row
	// takes the data set's peptide of its own spelling; failing that, the one peptide of the data
	// set that differs from it only in I and L, provided no other combined row has that spelling, and
	// it then reports the data set's spelling. Two peptides that differ only in I and L are both
	// real peptides when the search tells I from L, and each keeps its own row and its own counts.
	ilKey := strings.NewReplacer("L", "I").Replace

	searched := make([]string, len(evidences))
	combined := make(map[string]struct{}, len(evidences))
	for i := range evidences {
		searched[i] = evidences[i].Sequence
		combined[evidences[i].Sequence] = struct{}{}
	}

	chargeStates := make([]map[uint8]struct{}, len(evidences))
	bestPSM := make([]float64, len(evidences))

	// visit the data sets in name order: when they disagree on a peptide's protein, gene or I/L
	// spelling, the last one visited is reported, and it must be the same one on every run
	for _, k := range uti.SortedKeys(datasets) {

		os.Chdir(k)

		var evi rep.Evidence
		evi.RestoreGranular()

		// a decoy peptide is not reported in the data set, and the combined list holds no decoys
		bySequence := make(map[string]*rep.PeptideEvidence)
		byClass := make(map[string][]string)
		for j := range evi.Peptides {
			if evi.Peptides[j].IsDecoy {
				continue
			}
			sequence := evi.Peptides[j].Sequence
			if _, ok := bySequence[sequence]; !ok {
				byClass[ilKey(sequence)] = append(byClass[ilKey(sequence)], sequence)
			}
			bySequence[sequence] = &evi.Peptides[j]
		}

		for i := range evidences {

			peptide, ok := bySequence[searched[i]]
			if !ok {
				class := byClass[ilKey(searched[i])]
				if len(class) != 1 {
					continue
				}
				if _, listed := combined[class[0]]; listed {
					continue
				}
				peptide = bySequence[class[0]]
			}

			evidences[i].Sequence = peptide.Sequence
			evidences[i].Spc[k] = peptide.Spc
			evidences[i].Intensity[k] = peptide.Intensity

			for _, l := range peptide.Modifications.IndexSlice {
				if l.Type == mod.Assigned {
					evidences[i].AssignedMassDiffs[strconv.FormatFloat(l.MassDiff, 'f', 6, 64)] = 0
				}
			}

			evidences[i].ProteinID = peptide.ProteinID
			evidences[i].Protein = peptide.Protein
			evidences[i].ProteinDescription = peptide.ProteinDescription
			evidences[i].Gene = peptide.GeneName

			if chargeStates[i] == nil {
				chargeStates[i] = make(map[uint8]struct{})
			}
			for l := range peptide.ChargeState {
				chargeStates[i][l] = struct{}{}
			}
			for l := range chargeStates[i] {
				evidences[i].ChargeStates[l] = 0
			}

			if peptide.Probability > bestPSM[i] {
				bestPSM[i] = peptide.Probability
			}
			evidences[i].BestPSM = bestPSM[i]
		}

		os.Chdir(local)
	}

	os.Chdir(local)

	return evidences
}

// savePeptideAbacusResult creates a single report using 1 or more philosopher result files
func savePeptideAbacusResult(session string, evidences rep.CombinedPeptideEvidenceList, datasets map[string]rep.PSMEvidenceList, namesList []string, uniqueOnly, hasTMT bool, labelsList map[string]string) {

	// create result file
	output := fmt.Sprintf("%s%scombined_peptide.tsv", session, string(filepath.Separator))

	// create result file
	file, e := os.Create(output)
	if e != nil {
		msg.WriteFile(e, "fatal")
	}
	defer file.Close()

	line := "Sequence\tCharge States\tProbability\tAssigned Modifications\tGene\tProtein\tProtein ID\tProtein Description\t"

	for _, i := range namesList {
		line += fmt.Sprintf("%s Spectral Count\t", i)
		line += fmt.Sprintf("%s Intensity\t", i)
	}

	line += "\n"
	_, e = io.WriteString(file, line)
	if e != nil {
		msg.WriteToFile(e, "error")
	}

	// organize by group number
	sort.Sort(evidences)

	for _, i := range evidences {

		// incomplete records will existe due to differences between individual validation and iProphet results
		// ignore them bu checking empty fields
		if len(i.ChargeStates) == 0 {
			continue
		}

		var line string

		line += fmt.Sprintf("%s\t", i.Sequence)

		var c []string
		for _, j := range uti.SortedKeys(i.ChargeStates) {
			c = append(c, strconv.Itoa(int(j)))
		}
		line += fmt.Sprintf("%s\t", strings.Join(c, ","))

		line += fmt.Sprintf("%f\t", i.BestPSM)

		var m []string
		for j := range i.AssignedMassDiffs {
			m = append(m, j)
		}
		sort.Strings(m)
		line += fmt.Sprintf("%v\t", strings.Join(m, ","))

		line += fmt.Sprintf("%s\t", i.Gene)

		line += fmt.Sprintf("%s\t", i.Protein)

		line += fmt.Sprintf("%s\t", i.ProteinID)

		line += fmt.Sprintf("%s\t", i.ProteinDescription)

		for _, j := range namesList {
			line += fmt.Sprintf("%d\t%.4f\t", i.Spc[j], i.Intensity[j])
		}

		line += "\n"
		_, e = io.WriteString(file, line)
		if e != nil {
			msg.WriteToFile(e, "error")
		}

	}

	// copy to work directory
	sys.CopyFile(output, filepath.Base(output))

}
