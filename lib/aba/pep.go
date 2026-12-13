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
	// set as the protein it is reported on holds it, which can differ in I and L: the two are
	// joined on the sequence with I read as L, and the combined report takes the data set's spelling
	ilKey := strings.NewReplacer("I", "L").Replace

	var chargeMap = make(map[string][]uint8)
	var bestPSM = make(map[string]float64)

	// visit the data sets in name order: when they disagree on a peptide's protein or gene,
	// the last one visited is reported, and it must be the same one on every run
	for _, k := range uti.SortedKeys(datasets) {

		os.Chdir(k)

		var evi rep.Evidence
		evi.RestoreGranular()

		seqMap := make(map[string]string)
		SpcMap := make(map[string]int)
		IntMap := make(map[string]float64)
		ModsMap := make(map[string][]string)

		protIDMap := make(map[string]string)
		protMap := make(map[string]string)
		protDescMap := make(map[string]string)
		GeneMap := make(map[string]string)

		for _, j := range evi.Peptides {

			key := ilKey(j.Sequence)
			seqMap[key] = j.Sequence

			for _, k := range j.Modifications.IndexSlice {
				if k.Type == mod.Assigned {
					mass := strconv.FormatFloat(k.MassDiff, 'f', 6, 64)
					ModsMap[key] = append(ModsMap[key], mass)
				}
			}

			SpcMap[key] = j.Spc
			IntMap[key] = j.Intensity

			protIDMap[key] = j.ProteinID
			protMap[key] = j.Protein
			protDescMap[key] = j.ProteinDescription
			GeneMap[key] = j.GeneName

			// get all charge states
			for l := range j.ChargeState {
				chargeMap[key] = append(chargeMap[key], l)
			}

			if j.Probability > bestPSM[key] {
				bestPSM[key] = j.Probability
			}

		}

		for i := range evidences {
			key := ilKey(evidences[i].Sequence)
			if seq, ok := seqMap[key]; ok {
				evidences[i].Sequence = seq
			}
			spc, ok := SpcMap[key]
			if ok {
				evidences[i].Spc[k] = spc
			}
			it, ok := IntMap[key]
			if ok {
				evidences[i].Intensity[k] = it
			}
			m, ok := ModsMap[key]
			if ok {
				for _, l := range m {
					evidences[i].AssignedMassDiffs[l] = 0
				}
			}
			c, ok := chargeMap[key]
			if ok {
				for _, l := range c {
					evidences[i].ChargeStates[l] = 0
				}
			}
			id, ok := protIDMap[key]
			if ok {
				evidences[i].ProteinID = id
			}
			pro, ok := protMap[key]
			if ok {
				evidences[i].Protein = pro
			}
			desc, ok := protDescMap[key]
			if ok {
				evidences[i].ProteinDescription = desc
			}
			gene, ok := GeneMap[key]
			if ok {
				evidences[i].Gene = gene
			}
			prob, ok := bestPSM[key]
			if ok {
				evidences[i].BestPSM = prob
			}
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
