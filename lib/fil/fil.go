package fil

import (
	"cmp"
	"errors"
	"fmt"
	"github.com/Nesvilab/philosopher/lib/cla"
	"github.com/Nesvilab/philosopher/lib/id"
	"github.com/Nesvilab/philosopher/lib/inf"
	"github.com/Nesvilab/philosopher/lib/met"
	"github.com/Nesvilab/philosopher/lib/mod"
	"github.com/Nesvilab/philosopher/lib/msg"
	"github.com/Nesvilab/philosopher/lib/rep"
	"github.com/Nesvilab/philosopher/lib/sys"
	"github.com/Nesvilab/philosopher/lib/uti"
	"os"
	"path/filepath"
	"slices"
	"sort"
	"strings"
	"sync"

	"github.com/sirupsen/logrus"
)

// Run executes the Filter processing
func Run(f met.Data) met.Data {

	e := rep.New()
	var pep id.PepIDList
	var pro id.ProtIDList
	dbBin := f.Filter.DbBin

	if len(dbBin) == 0 {
		currentDir, err := os.Getwd()
		if err == nil {
			dbBin = currentDir
		}
	}

	if len(f.Filter.ProBin) > 0 {

		f.Filter.Razor = true

		if _, err := os.Stat(f.Filter.ProBin); err == nil {

			p := fmt.Sprintf("%s%s.meta/protxml.bin", f.Filter.ProBin, string(filepath.Separator))
			r := fmt.Sprintf("%s%s.meta/razor.bin", f.Filter.ProBin, string(filepath.Separator))

			logrus.Info("Fetching protein inference from ", f.Filter.ProBin)

			rdest := fmt.Sprintf("%s%s.meta%sprotxml.bin", f.Home, string(filepath.Separator), string(filepath.Separator))
			sys.CopyFile(p, rdest)

			rdest = fmt.Sprintf("%s%s.meta%srazor.bin", f.Home, string(filepath.Separator), string(filepath.Separator))
			sys.CopyFile(r, rdest)

		} else if errors.Is(err, os.ErrNotExist) {

			logrus.Warn("protein inference not found: ", f.Filter.ProBin)

			f.Filter.ProBin = ""
		}

	}

	logrus.Info("Processing peptide identification files")

	// if no method is selected, force the 2D to be default
	if len(f.Filter.Pox) > 0 && !f.Filter.TwoD && !f.Filter.Seq {
		f.Filter.TwoD = true
	}

	wg := sync.WaitGroup{}
	wg.Add(1)
	var protXML id.ProtXML
	go func() {
		defer wg.Done()
		if len(f.Filter.Pox) > 0 {
			protXML = ReadProtXMLInput(f.Filter.Pox, f.Filter.Tag, f.Filter.Weight, f.Filter.MinPepLen)
		}
	}()
	pepid, searchEngine := id.ReadPepXMLInput(f.Filter.Pex, f.Filter.Tag, f.Temp, f.Filter.Model)
	wg.Wait()

	f.SearchEngine = searchEngine

	groupVars, groupErr := ParseGroupVariables(f.Filter.Group)
	if groupErr != nil {
		msg.Custom(groupErr, "error")
	}
	grouped := len(groupVars) > 0

	// the Protein Evidence class goes on every PSM, for the reports to show, whether or not
	// the group FDR filtering stratifies on it
	AssignProteinEvidence(pepid, ProteinEvidenceMap(dbBin), f.Filter.Tag)

	if grouped {
		logrus.Info("Stratifying the FDR filtering by ", strings.Join(groupVars, ", "))
		AssignGroups(pepid, groupVars, f.Filter.Mods)
	}

	pepTDFile := filepath.Join(f.Home, PeptideTargetDecoyFile)
	thresholds := processPeptideIdentifications(pepid, f.Filter.Tag, f.Filter.PsmFDR, f.Filter.PepFDR, f.Filter.IonFDR, grouped, pepTDFile)

	if _, err := os.Stat(sys.ProBin()); err == nil {

		pro.Restore()

	} else if len(f.Filter.Pox) > 0 && !strings.EqualFold(f.Filter.Pox, "combined") {

		//protXML := ReadProtXMLInput(f.Filter.Pox, f.Filter.Tag, f.Filter.Weight)

		ProcessProteinIdentifications(protXML, f.Filter.PtFDR, f.Filter.PepFDR, f.Filter.ProtProb, f.Filter.Picked, f.Filter.Razor, false, f.Filter.Tag, f.Filter.MinPepLen)
		pro.Restore()

	} else {

		if f.Filter.Inference {

			var filteredPSM id.PepIDList
			filteredPSM.Restore("psm")

			pepid, razorMap, coverMap := inf.ProteinInference(filteredPSM)
			filteredPSM = nil

			pepid.Serialize("psm")
			pepid.Serialize("pep")
			pepid.Serialize("ion")

			processProteinInferenceIdentifications(pepid, razorMap, coverMap, f.Filter.PtFDR, f.Filter.PepFDR, f.Filter.ProtProb, f.Filter.Picked, f.Filter.Tag)
		}
	}

	var pepxml id.PepXML
	pepxml.Restore()

	// restoring for the modifications
	e.Mods = pepxml.Modifications
	e.AssembleSearchParameters(pepxml.SearchParameters)

	if f.Filter.Seq {
		// sequential analysis
		// filtered psm list and filtered prot list
		pep.Restore("psm")
		sequentialFDRControl(pep, pro, f.Filter.PsmFDR, f.Filter.PepFDR, f.Filter.IonFDR, thresholds, grouped, f.Filter.Tag)
		pep = nil

	} else if f.Filter.TwoD {

		// two-dimensional analysis
		// complete pep list and filtered mirror-image prot list
		twoDFDRFilter(pepxml.PeptideIdentification, pro, f.Filter.PsmFDR, f.Filter.PepFDR, f.Filter.IonFDR, grouped, f.Filter.Tag)

	}

	os.RemoveAll(sys.PepxmlBin())

	logrus.Info("Post processing identifications")

	var psm id.PepIDList
	psm.Restore("psm")
	e.AssemblePSMReport(psm, f.Filter.Tag)
	psm = nil

	var ion id.PepIDList
	ion.Restore("ion")
	e.AssembleIonReport(ion, f.Filter.Tag)
	ion = nil

	// evaluate modifications in data set
	if f.Filter.Mapmods {
		logrus.Info("Mapping modifications")
		//should include observed mods into mapping?
		e.MapMods()
	}

	var pept id.PepIDList
	pept.Restore("pep")
	e.AssemblePeptideReport(pept, f.Filter.Tag, grouped)
	pept = nil

	// evaluate modifications in data set
	if f.Filter.Mapmods {
		e.UpdatePeptideModCount()
	}

	// Apply the razor assignment to all data
	if f.Filter.Razor || len(f.Filter.ProBin) > 0 {
		e.ApplyRazorAssignment(f.Filter.Tag)
	}

	logrus.Info("Assigning protein identifications to layers")

	// object d is for reuising databasee paths
	e.UpdateLayerswithDatabase(dbBin, f.Filter.Tag)

	if len(f.Filter.Pox) > 0 || f.Filter.Inference {

		logrus.Info("Processing protein inference")
		pro.Restore()

		e.AssembleProteinReport(pro, f.Filter.Weight, dbBin, f.Filter.Tag)
		pro = nil

		logrus.Info("Synchronizing PSMs and proteins")

		e.SyncPSMToProteins(f.Filter.Tag)

		e.UpdateNumberOfEnzymaticTermini(f.Filter.Tag)

		e.CalculateProteinCoverage()
	}

	e = e.SyncPSMToPeptides(f.Filter.Tag)
	e = e.SyncPSMToPeptideIons(f.Filter.Tag)
	e = e.RemoveNonRazorProteinsNotPresentInPsms(f.Filter.Tag)

	var countPSM, countPep, countIon, coutProtein int
	for _, i := range e.PSM {
		if !i.IsDecoy {
			countPSM++
		}
	}

	for _, i := range e.Peptides {
		if !i.IsDecoy {
			countPep++
		}
	}

	for _, i := range e.Ions {
		if !i.IsDecoy {
			countIon++
		}
	}

	for _, i := range e.Proteins {
		if !i.IsDecoy {
			coutProtein++
		}
	}

	logrus.WithFields(logrus.Fields{
		"psms":     countPSM,
		"peptides": countPep,
		"ions":     countIon,
		"proteins": coutProtein,
	}).Info("Final report numbers after FDR filtering, and post-processing")
	logrus.Info("Saving")
	e.SerializeGranular()

	return f
}

// processPeptideIdentifications reads and process pepXML. It writes the peptides of the
// peptide-level FDR, targets and decoys, to pepTDFile. With grouped it filters each group
// AssignGroups labelled on its own, and it returns the probability threshold every group
// converged to at each level.
func processPeptideIdentifications(p id.PepIDListPtrs, decoyTag string, psm, peptide, ion float64, grouped bool, pepTDFile string) groupThresholds {

	// report charge profile
	var t, d int

	t, d = chargeProfile(p, 1, decoyTag)
	logrus.WithFields(logrus.Fields{
		"target": t,
		"decoy":  d,
	}).Info("1+ Charge profile")

	t, d = chargeProfile(p, 2, decoyTag)
	logrus.WithFields(logrus.Fields{
		"target": t,
		"decoy":  d,
	}).Info("2+ Charge profile")

	t, d = chargeProfile(p, 3, decoyTag)
	logrus.WithFields(logrus.Fields{
		"target": t,
		"decoy":  d,
	}).Info("3+ Charge profile")

	t, d = chargeProfile(p, 4, decoyTag)
	logrus.WithFields(logrus.Fields{
		"target": t,
		"decoy":  d,
	}).Info("4+ Charge profile")

	t, d = chargeProfile(p, 5, decoyTag)
	logrus.WithFields(logrus.Fields{
		"target": t,
		"decoy":  d,
	}).Info("5+ Charge profile")

	t, d = chargeProfile(p, 6, decoyTag)
	logrus.WithFields(logrus.Fields{
		"target": t,
		"decoy":  d,
	}).Info("6+ Charge profile")

	uniqPsms := GetUniquePSMs(p)
	uniqPeps := GetUniquePeptides(p)
	uniqIons := getUniquePeptideIons(p)

	logrus.WithFields(logrus.Fields{
		"psms":     len(p),
		"peptides": len(uniqPeps),
		"ions":     len(uniqIons),
	}).Info("Database search results")

	var thresholds groupThresholds
	var filteredPSM, filteredPeptides, filteredIons id.PepIDListPtrs

	if grouped {

		filteredPSM, thresholds.psm = filterByGroup(uniqPsms, psm, "PSM", decoyTag, nil)
		filteredPeptides, thresholds.peptide = filterByGroup(peptidesForFDR(p, grouped), peptide, "Peptide", decoyTag, nil)
		filteredIons, thresholds.ion = filterByGroup(uniqIons, ion, "Ion", decoyTag, nil)

	} else {

		var psmThreshold, peptideThreshold, ionThreshold float64

		filteredPSM, psmThreshold = PepXMLFDRFilter(uniqPsms, psm, "PSM", decoyTag, "")
		filteredPeptides, peptideThreshold = PepXMLFDRFilter(uniqPeps, peptide, "Peptide", decoyTag, "")
		filteredIons, ionThreshold = PepXMLFDRFilter(uniqIons, ion, "Ion", decoyTag, "")

		thresholds.psm = map[string]float64{"": psmThreshold}
		thresholds.peptide = map[string]float64{"": peptideThreshold}
		thresholds.ion = map[string]float64{"": ionThreshold}
	}

	// the entries are serialized only once every level has been filtered: the three lists
	// share their entries, and a filter writes the q-value of its level on them
	wg := sync.WaitGroup{}
	wg.Add(3)
	go func() { defer wg.Done(); filteredPSM.Serialize("psm") }()
	go func() { defer wg.Done(); filteredPeptides.Serialize("pep") }()
	go func() { defer wg.Done(); filteredIons.Serialize("ion") }()
	wg.Wait()

	// every peptide of the search, each with its best PSM, for IonQuant to compute a peptide FDR
	// across experiments. Without group FDR these are the peptides the peptide FDR above counted;
	// with it, that FDR counts a peptide once in each group it was seen in, and this list stays
	// one row per stripped sequence
	targets, decoys, err := writePeptideTargetDecoy(uniqPeps, decoyTag, pepTDFile)
	if err != nil {
		msg.WriteFile(fmt.Errorf("cannot write %s: %w", pepTDFile, err), "error")
	}
	logrus.WithFields(logrus.Fields{
		"target": targets,
		"decoy":  decoys,
	}).Info("Peptide target-decoy list written to ", pepTDFile)

	return thresholds
}

// chargeProfile ...
func chargeProfile(p id.PepIDListPtrs, charge uint8, decoyTag string) (t, d int) {

	for _, i := range p {
		if i.AssumedCharge == charge {
			if strings.HasPrefix(i.Protein, decoyTag) {
				d++
			} else {
				t++
			}
		}
	}

	return t, d
}

// GetUniquePSMs selects only unique pepetide ions for the given data structure
func GetUniquePSMs(p id.PepIDListPtrs) map[string]id.PepIDListPtrs {
	uniqMap := make(map[string]id.PepIDListPtrs)

	for _, i := range p {
		uniqMap[i.SpectrumFileName().Str()] = append(uniqMap[i.SpectrumFileName().Str()], i)
	}
	return uniqMap
}

// getUniquePeptideIons selects only unique pepetide ions for the given data structure
func getUniquePeptideIons(p id.PepIDListPtrs) map[string]id.PepIDListPtrs {

	uniqMap := ExtractIonsFromPSMs(p)

	return uniqMap
}

// ExtractIonsFromPSMs takes a pepidlist and transforms into an ion map
func ExtractIonsFromPSMs(p id.PepIDListPtrs) map[string]id.PepIDListPtrs {

	uniqMap := make(map[string]id.PepIDListPtrs)

	for _, i := range p {
		ion := fmt.Sprintf("%s#%d#%.4f", i.Peptide, i.AssumedCharge, i.CalcNeutralPepMass)
		uniqMap[ion] = append(uniqMap[ion], i)
	}

	// organize id list by score
	for _, v := range uniqMap {
		sortByProbability(v)
	}

	return uniqMap
}

// GetUniquePeptides selects only unique pepetide for the given data structure
func GetUniquePeptides(p id.PepIDListPtrs) map[string]id.PepIDListPtrs {

	uniqMap := make(map[string]id.PepIDListPtrs)

	for _, i := range p {
		uniqMap[i.Peptide] = append(uniqMap[i.Peptide], i)
	}

	// organize id list by score
	for _, v := range uniqMap {
		sortByProbability(v)
	}

	return uniqMap
}

// peptidesForFDR gives the peptides the peptide-level FDR scores. Without group FDR a peptide
// is a stripped sequence, as GetUniquePeptides has it. With group FDR it is a stripped sequence
// within one group, keyed by peptideKey: a sequence identified both unmodified and phosphorylated
// is a peptide of the unmodified group and another of the rare one, each scored on its best PSM
// of that group. Keyed by the sequence alone, the peptide took the group of its single best PSM,
// and its other forms passed the peptide FDR on that PSM without ever facing their own group.
func peptidesForFDR(p id.PepIDListPtrs, grouped bool) map[string]id.PepIDListPtrs {

	if !grouped {
		return GetUniquePeptides(p)
	}

	uniqMap := make(map[string]id.PepIDListPtrs)

	for _, i := range p {
		k := peptideKey(i, grouped)
		uniqMap[k] = append(uniqMap[k], i)
	}

	for _, v := range uniqMap {
		sortByProbability(v)
	}

	return uniqMap
}

// sequenceCount counts the stripped sequences of p, the unit the logs count peptides in whether
// or not the peptide FDR is grouped
func sequenceCount(p id.PepIDListPtrs) int {

	seen := make(map[string]struct{})
	for _, i := range p {
		seen[i.Peptide] = struct{}{}
	}

	return len(seen)
}

// peptideKey names the peptide a PSM counts towards at the peptide level: its stripped sequence,
// and with group FDR also the group AssignGroups labelled it with.
func peptideKey(i *id.PeptideIdentification, grouped bool) string {

	if !grouped {
		return i.Peptide
	}

	return i.Peptide + "#" + i.Class
}

// compareByProbability orders PSMs by Probability, the best first, and PSMs tied on it by spectrum,
// peptide, charge and protein, so that the order does not depend on the order they came in. The
// first PSM of a peptide or an ion is the one it is scored on and takes its group from, and the
// two passes of the sequential filter build their lists in different orders: without this
// tie-break, a peptide whose best PSMs tie across groups could be filed under one group in the
// first pass and under another in the second.
func compareByProbability(a, b *id.PeptideIdentification) int {

	if c := cmp.Compare(b.Probability, a.Probability); c != 0 {
		return c
	}

	if c := a.SpectrumFileName().Compare(b.SpectrumFileName()); c != 0 {
		return c
	}

	if c := strings.Compare(a.Peptide, b.Peptide); c != 0 {
		return c
	}

	if c := cmp.Compare(a.AssumedCharge, b.AssumedCharge); c != 0 {
		return c
	}

	return strings.Compare(a.Protein, b.Protein)
}

// sortByProbability sorts PSMs in compareByProbability order. That order leaves no two PSMs of
// a list tied, so it needs no stable sort to come out the same whatever the input order, and the
// comparison builds no string: it runs on the list of every peptide and ion, where ties on
// Probability are common
func sortByProbability(list id.PepIDListPtrs) {
	slices.SortFunc(list, compareByProbability)
}

// ReadProtXMLInput reads one or more fies and organize the data into PSM list
func ReadProtXMLInput(xmlFile, decoyTag string, weight float64, minPepLen ...int) id.ProtXML {

	pepLen := 7
	if len(minPepLen) > 0 {
		pepLen = minPepLen[0]
	}

	var protXML id.ProtXML

	protXML.Read(xmlFile, pepLen)

	protXML.DecoyTag = decoyTag

	protXML.MarkUniquePeptides(weight)

	protXML.PromoteProteinIDs()

	protXML.Serialize()

	return protXML
}

// ProcessProteinIdentifications checks if pickedFDR ar razor options should be applied to given data set, if they do,
// the inputed protXML data is processed before filtered.
func ProcessProteinIdentifications(p id.ProtXML, ptFDR, pepProb, protProb float64, isPicked, isRazor, isCombined bool, decoyTag string, minPepLen ...int) string {

	var pid id.ProtIDList

	// tagget / decoy / threshold
	t, d := proteinProfile(p)
	logrus.WithFields(logrus.Fields{
		"target": t,
		"decoy":  d,
	}).Info("Protein inference results")

	// applies pickedFDR algorithm
	if isPicked {
		p = PickedFDR(p)
	}

	// applies razor algorithm
	pepLen := 7
	if len(minPepLen) > 0 {
		pepLen = minPepLen[0]
	}
	if isRazor {
		p = RazorFilter(p, pepLen)
	}

	// run the FDR filter for proteins
	pid = ProtXMLFilter(p, ptFDR, pepProb, protProb, isPicked, isRazor, decoyTag)

	// save results on meta folder
	if isCombined {
		proBin := pid.SerializeToTemp()
		return proBin
	} else {
		pid.Serialize()
	}

	return ""
}

// processProteinInferenceIdentifications checks if pickedFDR ar razor options should be applied to given data set, if they do,
// the inputed Philosopher inference data is processed before filtered.
func processProteinInferenceIdentifications(psm id.PepIDList, razorMap map[string]string, coverMap map[string]float64, ptFDR, pepProb, protProb float64, isPicked bool, decoyTag string) {

	var t int
	var d int
	var proXML id.ProtXML
	var proGrps id.GroupList
	var proteinList = make(map[string]id.ProteinIdentification)

	// build the ProtXML strct
	grpID := id.GroupIdentification{
		GroupNumber: 0,
		Probability: 1.00,
	}

	proGrps = append(proGrps, grpID)

	proXML.DecoyTag = decoyTag
	proXML.Groups = proGrps

	for _, i := range psm {
		_, ok := proteinList[i.Protein]
		if !ok {

			// the header ProtXML.Read gives a protein without a description; the protein
			// report finds the database record from it, and slices it, so it cannot be empty
			p := id.ProteinIdentification{
				OriginalHeader: i.Protein + " ",
				GroupNumber:    0,
				GroupSiblingID: "a",
				ProteinName:    i.Protein,
				Picked:         0,
				HasRazor:       false,
			}

			proteinList[i.Protein] = p
		}
	}

	for i := range proteinList {
		if strings.HasPrefix(i, decoyTag) {
			d++
		} else {
			t++
		}
	}

	// add the razor / non-razor marked proteins
	var razorMarked = make(map[string]uint8)
	for _, i := range psm {

		pro := proteinList[i.Protein]
		razorProtein, ok := razorMap[i.Peptide]

		if ok && pro.ProteinName == razorProtein {

			pro.Length = 0
			pro.PercentCoverage = float32(coverMap[pro.ProteinName])
			pro.HasRazor = true

			if i.Probability > pro.Probability {
				pro.Probability = i.Probability
				pro.TopPepProb = i.Probability
			}

			razorMarked[pro.ProteinName] = 0

		} else {

			_, ok := razorMarked[pro.ProteinName]
			if !ok {
				pro.Length = 0
				pro.PercentCoverage = float32(coverMap[pro.ProteinName])
				pro.HasRazor = false

				if i.Probability > pro.Probability {
					pro.Probability = i.Probability
					pro.TopPepProb = i.Probability
				}

			}
		}

		proteinList[i.Protein] = pro
	}

	// add the ions
	//var addedIon = make(map[string]uint8)
	for _, i := range psm {

		pro := proteinList[i.Protein]
		razorProtein, ok := razorMap[i.Peptide]

		if ok && pro.ProteinName == razorProtein {

			pro.UniqueStrippedPeptides = append(pro.UniqueStrippedPeptides, i.Peptide)
			pro.TotalNumberPeptides++

			pep := id.PeptideIonIdentification{
				PeptideSequence:    i.Peptide,
				ModifiedPeptide:    i.ModifiedPeptide,
				Charge:             i.AssumedCharge,
				Weight:             1,
				GroupWeight:        0,
				CalcNeutralPepMass: i.CalcNeutralPepMass,
				Razor:              1,
			}

			for _, j := range uti.SortedKeys(i.AlternativeProteins) {
				pep.PeptideParentProtein = append(pep.PeptideParentProtein, j)
				pro.IndistinguishableProtein = append(pro.IndistinguishableProtein, j)
			}

			if i.Probability > pep.InitialProbability {
				pep.InitialProbability = i.Probability
			}

			if len(i.AlternativeProteins) < 2 {
				pep.IsUnique = true
			} else {
				pep.IsUnique = false
			}

			pep.Modifications.Index = make(map[string]mod.Modification)
			for k, v := range i.Modifications.ToMap().Index {
				pep.Modifications.Index[k] = v
			}

			pro.HasRazor = true
			pro.PeptideIons = append(pro.PeptideIons, pep)

			proteinList[i.Protein] = pro

		} else {

			pro.UniqueStrippedPeptides = append(pro.UniqueStrippedPeptides, i.Peptide)
			pro.TotalNumberPeptides++

			pep := id.PeptideIonIdentification{
				PeptideSequence:    i.Peptide,
				ModifiedPeptide:    i.ModifiedPeptide,
				Charge:             i.AssumedCharge,
				Weight:             0,
				GroupWeight:        0,
				CalcNeutralPepMass: i.CalcNeutralPepMass,
				Razor:              0,
			}

			if i.Probability > pep.InitialProbability {
				pep.InitialProbability = i.Probability
			}

			if len(i.AlternativeProteins) < 2 {
				pep.IsUnique = true
			} else {
				pep.IsUnique = false
			}

			pep.Modifications.Index = make(map[string]mod.Modification)
			for k, v := range i.Modifications.ToMap().Index {
				pep.Modifications.Index[k] = v
			}

			pro.PeptideIons = append(pro.PeptideIons, pep)

			proteinList[i.Protein] = pro

		}
	}

	for _, i := range proteinList {
		proXML.Groups[0].Proteins = append(proXML.Groups[0].Proteins, i)
	}

	// tagget / decoy / threshold
	logrus.WithFields(logrus.Fields{
		"target": t,
		"decoy":  d,
	}).Info("Protein inference results")

	// run the FDR filter for proteins
	pid := ProtXMLFilter(proXML, ptFDR, pepProb, protProb, false, true, decoyTag)

	// save results on meta folder
	pid.Serialize()

}

// proteinProfile ...
func proteinProfile(p id.ProtXML) (t, d int) {

	for _, i := range p.Groups {
		for _, j := range i.Proteins {
			if cla.IsDecoyProtein(j, p.DecoyTag) {
				d++
			} else {
				t++
			}
		}
	}

	return t, d
}

// extractPSMfromPepXML retrieves all psm from protxml that maps into pepxml files
// using protein names from <protein> and <alternative_proteins> tags
func extractPSMfromPepXML(filter string, peplist id.PepIDList, pro id.ProtIDList) id.PepIDListPtrs {

	var protmap = make(map[string]struct{})
	// the index in peplist of the PSM kept for each spectrum; a later match replaces an earlier one
	var selected = make(map[id.SpectrumType]int)
	var output id.PepIDListPtrs

	if filter == "sequential" {

		// get all protein and peptide pairs from protxml
		for _, i := range pro {
			for _, j := range i.UniqueStrippedPeptides {
				key := fmt.Sprintf("%s#%s", i.ProteinName, j)
				protmap[key] = struct{}{}
			}
		}

		for idx, i := range peplist {

			key := fmt.Sprintf("%s#%s", i.Protein, i.Peptide)

			_, ok := protmap[key]
			if ok {
				selected[i.SpectrumFileName()] = idx
			} else {

				for j := range i.AlternativeProteins {
					key := fmt.Sprintf("%s#%s", j, i.Peptide)
					_, ap := protmap[key]
					if ap {
						selected[i.SpectrumFileName()] = idx
					}
				}

			}

		}

	} else if filter == "2d" {

		// get all protein names from protxml
		for _, i := range pro {
			protmap[string(i.ProteinName)] = struct{}{}
		}

		for idx, i := range peplist {
			_, ok := protmap[string(i.Protein)]
			if ok {
				selected[i.SpectrumFileName()] = idx
			} else {
				for j := range i.AlternativeProteins {
					_, ap := protmap[j]
					if ap {
						selected[i.SpectrumFileName()] = idx
					}
				}
			}
		}

	}

	// return the kept PSMs in peplist order; the order of a map range changes from run to run,
	// and it decides which of several tied PSMs later represents a peptide or an ion
	kept := make([]int, 0, len(selected))
	for _, idx := range selected {
		kept = append(kept, idx)
	}
	sort.Ints(kept)

	output = make(id.PepIDListPtrs, 0, len(kept))
	for _, idx := range kept {
		output = append(output, &peplist[idx])
	}

	return output
}

// proteinProfileWithList
func proteinProfileWithList(list []id.ProteinIdentification, decoyTag string) (t, d int) {

	for i := range list {
		if cla.IsDecoyProtein(list[i], decoyTag) {
			d++
		} else {
			t++
		}
	}
	return t, d
}
