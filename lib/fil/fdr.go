package fil

import (
	"errors"
	"fmt"
	"math"
	"slices"
	"sort"
	"strings"
	"sync"

	"github.com/Nesvilab/philosopher/lib/cla"
	"github.com/Nesvilab/philosopher/lib/id"
	"github.com/Nesvilab/philosopher/lib/msg"
	"github.com/Nesvilab/philosopher/lib/raz"
	"github.com/Nesvilab/philosopher/lib/uti"

	"github.com/sirupsen/logrus"
)

// groupThresholds holds the probability threshold every group converged to at each of the
// PSM, peptide and ion levels. Without group FDR there is a single group, the empty label.
type groupThresholds struct {
	psm     map[string]float64
	peptide map[string]float64
	ion     map[string]float64
	// scoredOn holds the PSM the first pass scored a sequence on, for the sequences whose best
	// PSM failed the PSM FDR of its group while another of their PSMs passed in its own group;
	// the second pass of the sequential filter gets only the PSMs that passed
	scoredOn map[string]id.PeptideIdentification
}

// filterByGroup runs the FDR filter once per group, the groups being the labels AssignGroups
// wrote on the entries, and returns what the groups kept together with the probability
// threshold each one converged to. A nil bounds leaves the groups unbounded; otherwise a
// group is filtered no lower than boundFor gives for it.
func filterByGroup(input map[string]id.PepIDListPtrs, targetFDR float64, level, decoyTag string, bounds map[string]float64) (id.PepIDListPtrs, map[string]float64) {

	labels, groups := groupsOf(input)

	var combined id.PepIDListPtrs
	thresholds := make(map[string]float64, len(labels))

	for _, label := range labels {

		logrus.Info("Filtering ", level, " group ", label)

		// a bounded pass filters what the first pass already kept, so a group in it holding no
		// decoy is what the first pass is expected to leave, not a group too thin to estimate
		if bounds == nil {
			warnThinGroup(groups[label], targetFDR, level, label, decoyTag)
		}

		var filtered id.PepIDListPtrs
		var threshold float64

		if bounds == nil {
			filtered, threshold = PepXMLFDRFilter(groups[label], targetFDR, level, decoyTag, "")
		} else {
			filtered, threshold = PepXMLFDRFilter(groups[label], targetFDR, level, decoyTag, "", boundFor(bounds, label, level))
		}

		thresholds[label] = threshold
		combined = append(combined, filtered...)
	}

	return combined, thresholds
}

// boundFor gives a group the lower probability bound the pass before it left. A group that
// pass never scored has none of its own: an entry is labelled by the group of the PSM it is
// scored on, and the second pass scores a peptide or an ion on a smaller set of PSMs than the
// first, so a label can reach it that the first pass never produced. Such a group takes the
// most stringent bound of the groups that were scored, rather than the zero of a missing map
// entry, which would let the one group the first pass never vetted be the only one filtered
// with no bound at all.
func boundFor(bounds map[string]float64, label, level string) float64 {

	if bound, ok := bounds[label]; ok {
		return bound
	}

	var strictest float64
	for _, bound := range bounds {
		strictest = math.Max(strictest, bound)
	}

	logrus.Warn("The ", level, " group ", label, " was not filtered in the first pass: filtering it no lower than ", strictest, ", the most stringent bound of the groups that were")

	return strictest
}

// warnThinGroup reports a group too small for the FDR it is filtered at: one holding no decoy,
// which leaves its FDR with nothing to estimate from, and one holding fewer targets than a
// single decoy needs for that estimate to stay within the target FDR, a hundred of them at 1%.
// Both pass their whole membership at whatever threshold the data reaches, and both are left
// to: the group is still worth filtering on its own, and the alternative is dropping it.
func warnThinGroup(group map[string]id.PepIDListPtrs, targetFDR float64, level, label, decoyTag string) {

	targets, decoys := groupProfile(group, level, decoyTag)

	switch {

	case decoys == 0:
		logrus.Warn("The ", level, " group ", label, " holds no decoy: its FDR cannot be estimated, and the ", targets, " targets it holds are kept")

	case targetFDR > 0 && float64(targets)*targetFDR < 1:
		logrus.Warn("The ", level, " group ", label, " holds ", targets, " targets, fewer than the ", int(math.Ceil(1/targetFDR)), " a single decoy needs to stay within ", targetFDR*100, "% FDR: its threshold can only sit above the best-scoring decoy it holds")
	}
}

// groupProfile counts the targets and the decoys of a group the way the filter counts them:
// every entry at the PSM level, the best-scoring entry of each peptide or ion at the other two.
func groupProfile(group map[string]id.PepIDListPtrs, level, decoyTag string) (targets, decoys int) {

	count := func(i *id.PeptideIdentification) {
		if cla.IsDecoyPSM(*i, decoyTag) {
			decoys++
		} else {
			targets++
		}
	}

	for _, entries := range group {

		if len(entries) == 0 {
			continue
		}

		if strings.EqualFold(level, "PSM") {
			for _, i := range entries {
				count(i)
			}
			continue
		}

		count(entries[0])
	}

	return targets, decoys
}

// warnFailedInBestGroup reports the sequences the grouped peptide FDR rejected although another
// of their forms, on its own, clears the thresholds of its own group. The peptide FDR scores a
// sequence on its best PSM, in the group of that PSM only, and the sequence passes or fails there
// with all its forms. A sequence whose best PSM is phosphorylated and fails the rare group gets
// no peptide, even when its best unmodified PSM clears the PSM and the peptide thresholds the
// unmodified group converged to; the second pass of the sequential filter, which scores it on
// the same PSM, then removes its PSMs and ions as well. peptides are the sequences the peptide
// FDR scored, each with its PSMs best first, and passed the entries it kept. A group with no
// peptide threshold, none of whose sequences had its best PSM in it, cannot be judged and is
// skipped. It returns the number of sequences it reports.
func warnFailedInBestGroup(peptides map[string]id.PepIDListPtrs, passed id.PepIDListPtrs, t groupThresholds, decoyTag string) int {

	kept := make(map[string]struct{}, len(passed))
	for _, i := range passed {
		kept[i.Peptide] = struct{}{}
	}

	var lost []string

	for _, sequence := range uti.SortedKeys(peptides) {

		psms := peptides[sequence]
		if len(psms) == 0 || cla.IsDecoyPSM(*psms[0], decoyTag) {
			continue
		}

		if _, ok := kept[sequence]; ok {
			continue
		}

		// best first: the first PSM of a group is the best of the sequence's form in that group
		seen := map[string]bool{psms[0].Class: true}
		for _, i := range psms[1:] {

			if seen[i.Class] {
				continue
			}
			seen[i.Class] = true

			psmThreshold, scoredPSM := t.psm[i.Class]
			peptideThreshold, scoredPeptide := t.peptide[i.Class]
			if scoredPSM && scoredPeptide && i.Probability >= psmThreshold && i.Probability >= peptideThreshold {
				lost = append(lost, sequence)
				break
			}
		}
	}

	if len(lost) > 0 {
		shown := strings.Join(lost[:min(len(lost), 10)], ", ")
		if len(lost) > 10 {
			shown += ", ..."
		}
		sequences := "sequences"
		if len(lost) == 1 {
			sequences = "sequence"
		}
		logrus.Warn("The peptide FDR rejected ", len(lost), " ", sequences, " in the group of the best PSM, the only group a sequence is scored in, although another form clears the PSM and peptide thresholds of its own group: ", shown)
	}

	return len(lost)
}

// failedBestPSMs returns a copy of the PSM each sequence of peptides was scored on, its best,
// for the sequences whose best PSM is not one of passed, the PSMs that passed the PSM FDR, while
// another of their PSMs is. Those are the PSMs the second pass of the sequential filter, which
// starts from passed, would otherwise not see. peptides are the sequences the first pass scored,
// each with its PSMs best first. Without group FDR a sequence whose best PSM fails the PSM FDR
// has no other PSM that passes it, and there is none.
func failedBestPSMs(peptides map[string]id.PepIDListPtrs, passed id.PepIDListPtrs) map[string]id.PeptideIdentification {

	kept := make(map[*id.PeptideIdentification]struct{}, len(passed))
	reached := make(map[string]struct{}, len(passed))
	for _, i := range passed {
		kept[i] = struct{}{}
		reached[i.Peptide] = struct{}{}
	}

	failed := make(map[string]id.PeptideIdentification)
	for sequence, psms := range peptides {
		if len(psms) == 0 {
			continue
		}
		if _, ok := reached[sequence]; !ok {
			continue
		}
		if _, ok := kept[psms[0]]; ok {
			continue
		}
		failed[sequence] = *psms[0]
	}

	return failed
}

// scoreAsTheFirstPass puts the PSM the first pass scored a sequence on, from scoredOn, in front
// of the sequence's PSMs in peptides, the second pass's, and returns the number of sequences it
// did that for. The second pass then scores and files every sequence as the first did, on its
// best PSM, in the group of that PSM, against the threshold that group converged to. Without it
// a sequence whose best PSM failed the PSM FDR was scored on another form, and filed under its
// group: the second pass could reject there a sequence the first accepted, and remove PSMs and
// ions that passed their own group's FDR, or count a decoy in a group the first pass had not,
// raising its threshold. The PSM put back is a peptide entry only: it is no PSM or ion of the
// second pass.
func scoreAsTheFirstPass(peptides map[string]id.PepIDListPtrs, scoredOn map[string]id.PeptideIdentification) int {

	n := 0
	for sequence, best := range scoredOn {
		psms, ok := peptides[sequence]
		if !ok {
			continue
		}
		peptides[sequence] = append(id.PepIDListPtrs{&best}, psms...)
		n++
	}

	return n
}

// zeroBounds gives every group of thresholds a lower bound of zero, which is the bound the
// sequential filter puts on the PSM level.
func zeroBounds(thresholds map[string]float64) map[string]float64 {

	bounds := make(map[string]float64, len(thresholds))
	for label := range thresholds {
		bounds[label] = 0
	}

	return bounds
}

// PepXMLFDRFilter processes and calculates the FDR at the PSM, Ion or Peptide level
// targetProbOpt (optional): minimum Probability bound, used for sequential FDR filtering.
// If targetProbOpt is provided (e.g., 0.96), only entries with Probability >= targetProb are considered when determining the threshold.
func PepXMLFDRFilter(input map[string]id.PepIDListPtrs, targetFDR float64, level, decoyTag, debug string, targetProbOpt ...float64) (id.PepIDListPtrs, float64) {

	//var msg string
	var calcFDR float64
	var list id.PepIDListPtrs
	var minProb float64 = 10

	// move all entries from map to list for psm, peptide, and ion. The keys are visited in
	// sorted order: the list is sorted by Probability next, and entries tied on every sort
	// key would otherwise keep the map's random order and differ from run to run
	keys := uti.SortedKeys(input)
	if strings.EqualFold(level, "PSM") {
		for _, k := range keys {
			list = append(list, input[k]...)
		}
	} else if strings.EqualFold(level, "Peptide") {
		// 0 index means the one with the highest score
		for _, k := range keys {
			list = append(list, input[k][0])
		}
	} else if strings.EqualFold(level, "Ion") {
		// 0 index means the one with the highest score
		for _, k := range keys {
			list = append(list, input[k][0])
		}
	}

	// Optional minimum probability bound (sequential behavior).
	minProbBound := math.Inf(-1)
	if len(targetProbOpt) > 0 {
		minProbBound = targetProbOpt[0]
	}

	if len(list) > 0 {
		// compute pepID qvalues using Probability and add them to the list, the resulting list is sorted by Probability in descending order
		computePepIDQvalue(list, level, decoyTag)

		// a peptide or an ion is scored on its first PSM only. Its other PSMs take the same
		// q-value: the reports read it from the best PSM they find, which on a tie in
		// Probability can be any of them, and they held 0 or a q-value from an earlier pass
		for _, k := range keys {
			group := input[k]
			for _, psm := range group[1:] {
				switch {
				case strings.EqualFold(level, "Peptide"):
					psm.PeptideQvalue = group[0].PeptideQvalue
				case strings.EqualFold(level, "Ion"):
					psm.IonQvalue = group[0].IonQvalue
				}
			}
		}

		// retrieve extract q-value based on level and determine minProb
		getQvalue := func(item *id.PeptideIdentification, level string) float64 {
			switch level {
			case "PSM":
				return item.Qvalue
			case "Peptide":
				return item.PeptideQvalue
			case "Ion":
				return item.IonQvalue
			default:
				return math.NaN() // fallback if unknown level
			}
		}

		// every entry is a candidate, the last one included: a group whose FDR never exceeds
		// the target keeps all of it, and the second pass of the sequential filter, whose list
		// ends at the threshold of the first, keeps the entry sitting on that threshold
		for j := range list {
			if list[j].Probability < minProbBound {
				break // early break as list is sorted by Probability descending order
			}

			qval := getQvalue(list[j], level)
			if qval <= targetFDR {
				minProb = list[j].Probability
				calcFDR = qval
			}
		}

	}

	// retain only qualified ones to list
	cleanlist := make(id.PepIDListPtrs, 0)
	decoys := 0
	targets := 0

	for i := range list {
		if list[i].Probability >= minProb {

			cleanlist = append(cleanlist, list[i])

			if cla.IsDecoyPSM(*list[i], decoyTag) {
				decoys++
			} else {
				targets++
			}
		}
	}

	// print basic info
	if minProbBound < 0 {
		msg := fmt.Sprintf("Converged to %.2f %% FDR with %d %ss", calcFDR*100, targets, level)
		logrus.WithFields(logrus.Fields{
			"decoy":     decoys,
			"total":     (targets + decoys),
			"threshold": minProb,
		}).Info(msg)
	} else {
		logrus.WithFields(logrus.Fields{
			"decoy":     decoys,
			"total":     (targets + decoys),
			"threshold": minProb,
		}).Info(fmt.Sprintf("%d %ss", targets, level))
	}

	return cleanlist, minProb
}

func computePepIDQvalue(list id.PepIDListPtrs, level, decoyTag string) {

	var targets uint
	var decoys uint

	// Sort by Probability descending. A deterministic secondary key on ties
	// guarantees reproducible ordering: Go's sort.Slice is not stable and the
	// input list is built from map iteration, so without a tie-breaker the
	// within-tier order (and therefore the FDR bookkeeping below) can differ
	// between runs on identical input.
	sortByProbability(list)

	// Build the Probability -> FDR map using cumulative counts at the END of
	// each probability tier (i.e. counts over ALL entries with Probability
	// >= p). Recording the value at the last position of the tier, rather
	// than the first, makes the FDR invariant to the relative order of tied
	// entries and matches the standard "FDR at threshold p" definition.
	var probFDRMap = make(map[float64]float64)
	limit := len(list)

	for i := 0; i < limit; i++ {
		pepID := list[i]

		if cla.IsDecoyPSM(*pepID, decoyTag) {
			decoys++
		} else {
			targets++
		}

		if i == limit-1 || list[i+1].Probability != pepID.Probability {
			if targets > 0 {
				probFDRMap[pepID.Probability] = float64(decoys) / float64(targets)
			} else {
				probFDRMap[pepID.Probability] = 1
			}
		}
	}

	// iterative over Probability from lowest to highest, assigning each Qvalue as the smallest FDR
	minFDR := probFDRMap[list[limit-1].Probability]

	assignQvalue := func(i int, val float64) {
		switch strings.ToLower(level) {
		case "psm":
			list[i].Qvalue = val
		case "peptide":
			list[i].PeptideQvalue = val
		case "ion":
			list[i].IonQvalue = val
		}
	}

	assignQvalue(limit-1, minFDR)

	for i := limit - 2; i >= 0; i-- {
		fdr := probFDRMap[list[i].Probability]
		if fdr < minFDR {
			minFDR = fdr
		}
		assignQvalue(i, minFDR)
	}

}

// PickedFDR employs the picked FDR strategy
func PickedFDR(p id.ProtXML) id.ProtXML {

	// var appMap = make(map[string]int)
	var targetMap = make(map[string]float64)
	var decoyMap = make(map[string]float64)
	var recordMap = make(map[string]int)

	// collect all proteins from every group
	for _, i := range p.Groups {
		for _, j := range i.Proteins {
			if cla.IsDecoyProtein(j, p.DecoyTag) {
				decoyMap[string(j.ProteinName)] = j.TopPepProb
			} else {
				targetMap[string(j.ProteinName)] = j.TopPepProb
			}
		}
	}

	// check unique targets
	for k := range targetMap {
		iKey := fmt.Sprintf("%s%s", p.DecoyTag, k)
		_, ok := decoyMap[iKey]
		if !ok {
			recordMap[k] = 1
		}
	}

	// check unique decoys
	for k := range decoyMap {
		iKey := strings.Replace(k, p.DecoyTag, "", -1)
		_, ok := targetMap[iKey]
		if !ok {
			recordMap[k] = 1
		}
	}

	// check paired observations
	for k, v := range targetMap {

		iKey := fmt.Sprintf("%s%s", p.DecoyTag, k)
		vok, ok := decoyMap[iKey]
		if ok {
			if vok > v {
				recordMap[k] = 0
				recordMap[iKey] = 1
			} else if v > vok {
				recordMap[k] = 1
				recordMap[iKey] = 0
			} else {
				recordMap[k] = 1
				recordMap[iKey] = 1
			}
		}
	}

	// collect all proteins from every group
	for i := range p.Groups {
		for j := range p.Groups[i].Proteins {

			v, ok := recordMap[string(p.Groups[i].Proteins[j].ProteinName)]
			if ok {
				p.Groups[i].Proteins[j].Picked = v
			}
		}
	}

	return p
}

// RazorCandidateMap is a list of razor candidates
//type RazorCandidateMap map[string]RazorCandidate

// razorProtein chooses the razor protein of a peptide that no protein holds with a weight above
// 0.5, among mapped, the proteins the peptide maps to: the one with the highest group weight; of
// those tied on it, the one with the most peptides; of those, a target before a decoy; and of
// those, the first by group sibling ID and name. Each step chooses only among the proteins tied at
// the step before. Comparing every mapped protein at a later step let a protein that had lost on
// group weight win on peptides or on its name: 'a#rev_...' sorts before 'a#sp|...', so a decoy
// holding the peptide with no weight took it, and the reports then dropped a peptide the filter
// had kept as a target. The proteins listed only as indistinguishable from another or as parents
// of the peptide carry no weight of their own (-1): one of them is chosen only when it is the one
// protein mapped. An empty string means the peptide has no razor protein.
func razorProtein(mapped map[string]raz.MappedProtein, decoyTag string) string {

	proteins := uti.SortedKeys(mapped)
	if len(proteins) == 1 {
		return proteins[0]
	}

	proteins = withHighest(proteins, func(pt string) float64 { return mapped[pt].GW })
	proteins = withHighest(proteins, func(pt string) float64 { return float64(mapped[pt].TNP) })
	if len(proteins) == 0 {
		return ""
	}

	if len(decoyTag) > 0 {
		var targets []string
		for _, pt := range proteins {
			if !strings.HasPrefix(pt, decoyTag) {
				targets = append(targets, pt)
			}
		}
		if len(targets) > 0 {
			proteins = targets
		}
	}

	return slices.MinFunc(proteins, func(a, b string) int {
		return strings.Compare(mapped[a].SID+"#"+a, mapped[b].SID+"#"+b)
	})
}

// withHighest returns the proteins whose value is the highest of them, a value below 0, which a
// protein without a weight of its own carries, never counting
func withHighest(proteins []string, value func(string) float64) []string {

	top := math.Inf(-1)
	for _, pt := range proteins {
		if v := value(pt); v >= 0 && v > top {
			top = v
		}
	}

	var highest []string
	for _, pt := range proteins {
		if value(pt) == top {
			highest = append(highest, pt)
		}
	}

	return highest
}

// RazorFilter classifies peptides as razor
func RazorFilter(p id.ProtXML, minPepLen ...int) id.ProtXML {
	pepLen := 7
	if len(minPepLen) > 0 {
		pepLen = minPepLen[0]
	}

	var r raz.RazorMap = make(map[string]raz.RazorCandidate)
	var rList []string

	// perform a test load of the razor assingment, if there's a file, then the assignment is skipped, and the current file used.
	r.Restore(true)
	if len(r) == 0 {

		// for each peptide sequence, collapse all parent protein peptides from ions originated from the same sequence
		for _, i := range p.Groups {
			for _, j := range i.Proteins {
				for _, k := range j.PeptideIons {

					v, ok := r[k.PeptideSequence]
					if !ok {

						var rc raz.RazorCandidate
						rc.Sequence = k.PeptideSequence
						rc.MappedProteins = make(map[string]raz.MappedProtein)

						rc.MappedProteins[j.ProteinName] = raz.MappedProtein{
							W:   k.Weight,
							GW:  k.GroupWeight,
							TNP: j.TotalNumberPeptides,
							SID: j.GroupSiblingID,
						}

						for _, i := range j.IndistinguishableProtein {
							rc.MappedProteins[i] = raz.MappedProtein{
								W:   -1,
								GW:  -1,
								TNP: -1,
								SID: "zzz",
							}
						}

						for _, i := range k.PeptideParentProtein {
							rc.MappedProteins[i] = raz.MappedProtein{
								W:   -1,
								GW:  -1,
								TNP: -1,
								SID: "zzz",
							}
						}

						r[k.PeptideSequence] = rc

					} else {
						var c = v

						// doing like this will allow proteins that map to shared peptidesto be considered
						c.MappedProteins[j.ProteinName] = raz.MappedProtein{
							W:   k.Weight,
							GW:  k.GroupWeight,
							TNP: j.TotalNumberPeptides,
							SID: j.GroupSiblingID,
						}
						r[k.PeptideSequence] = c

					}

				}
			}
		}

		// this will make the assignment more deterministic
		for k := range r {
			rList = append(rList, k)
		}
		sort.Strings(rList)

		var razorPair = make(map[string]string)

		// get the best protein candidate for each peptide sequence and make the razor pair
		for _, k := range rList {
			// 1st pass: mark all cases with weight > 0.5. Proteins are visited in sorted order,
			// so that when two of them pass, the same one is chosen on every run
			for _, pt := range uti.SortedKeys(r[k].MappedProteins) {
				if r[k].MappedProteins[pt].W > 0.5 {
					razorPair[k] = pt
				}
			}
		}

		// 2nd pass: a peptide no protein holds with a weight above 0.5 goes to the protein
		// razorProtein chooses
		for _, k := range rList {
			if _, ok := razorPair[k]; !ok {
				razorPair[k] = razorProtein(r[k].MappedProteins, p.DecoyTag)
			}
		}

		for _, k := range rList {
			pt, ok := razorPair[k]
			if ok {
				razor := r[k]
				razor.MappedProtein = pt
				r[k] = razor
			}
		}

		r.Serialize()
	}

	for i := range p.Groups {
		for j := range p.Groups[i].Proteins {
			for k := range p.Groups[i].Proteins[j].PeptideIons {
				v, ok := r[string(p.Groups[i].Proteins[j].PeptideIons[k].PeptideSequence)]
				if ok {
					if p.Groups[i].Proteins[j].ProteinName == v.MappedProtein {
						p.Groups[i].Proteins[j].PeptideIons[k].Razor = 1
						p.Groups[i].Proteins[j].HasRazor = true
					}
				}
			}
		}
	}

	// mark as razor all peptides in the reference map
	for i := range p.Groups {
		for j := range p.Groups[i].Proteins {
			var r float64
			for k := range p.Groups[i].Proteins[j].PeptideIons {

				if p.Groups[i].Proteins[j].PeptideIons[k].Razor == 1 || p.Groups[i].Proteins[j].PeptideIons[k].IsUnique {
					if (p.Groups[i].Proteins[j].PeptideIons[k].InitialProbability > r) && (p.Groups[i].Proteins[j].PeptideIons[k].PeptideLength >= pepLen) {
						r = p.Groups[i].Proteins[j].PeptideIons[k].InitialProbability
					}
				}
			}
			p.Groups[i].Proteins[j].TopPepProb = r
		}
	}

	return p
}

// ProtXMLFilter filters the protein list under a specific fdr
func ProtXMLFilter(p id.ProtXML, targetFDR, pepProb, protProb float64, isPicked, isRazor bool, decoyTag string) id.ProtIDList {

	//var proteinIDs ProtIDList
	var list id.ProtIDList
	var targets float64
	var decoys float64
	var calcFDR float64
	var minProb float64 = 10

	// collect all proteins from every group into a list
	for i := range p.Groups {
		for j := range p.Groups[i].Proteins {

			if isRazor {

				if isPicked {
					if p.Groups[i].Proteins[j].Picked == 1 && p.Groups[i].Proteins[j].HasRazor {
						list = append(list, p.Groups[i].Proteins[j])
					}
				} else {
					if p.Groups[i].Proteins[j].HasRazor {
						list = append(list, p.Groups[i].Proteins[j])
					}
				}

			} else {

				if isPicked {
					if p.Groups[i].Proteins[j].TopPepProb >= protProb && p.Groups[i].Proteins[j].Picked == 1 {
						list = append(list, p.Groups[i].Proteins[j])
					}

				} else {
					if p.Groups[i].Proteins[j].TopPepProb >= pepProb && p.Groups[i].Proteins[j].TopPepProb >= protProb {
						list = append(list, p.Groups[i].Proteins[j])
					}
				}
			}
		}
	}

	// compute top protein qvalues using TopPepProb and add them to the list
	FDRMap := computeProteinQvalue(list, p.DecoyTag)

	// determine the minimal TopPepProb corresponding to the target FDR
	var topPepProb []float64
	for k := range FDRMap {
		topPepProb = append(topPepProb, k)
	}

	sort.Sort(sort.Reverse(sort.Float64Slice(topPepProb)))

	var currentTopPepProb = 10.0
	var currentFDR = 0.0
	var probArray []float64
	var probIndex int
	var probList = make(map[float64]uint8)

	for i := range topPepProb {

		// for inspections
		// fmt.Println(topPepProb[i], "\t", FDRMap[topPepProb[i]], "\t", uti.ToFixed(FDRMap[topPepProb[i]], 4), "\t", uti.Round(FDRMap[topPepProb[i]]*100, 5, 2))

		probArray = append(probArray, topPepProb[i])

		if FDRMap[topPepProb[i]] <= targetFDR {

			probList[topPepProb[i]] = 0
			minProb = topPepProb[i]
			calcFDR = FDRMap[topPepProb[i]]

			if topPepProb[i] < currentTopPepProb {
				currentTopPepProb = topPepProb[i]
				probIndex = i
			}

			if FDRMap[topPepProb[i]] > currentFDR {
				currentFDR = FDRMap[topPepProb[i]]
			}
		}

	}

	if currentTopPepProb == 10 {
		msg.Custom(errors.New("the protein FDR filter didn't reach the desired threshold, try a higher threshold using the --prot parameter"), "fatal")
	}

	// if the current protein block threshold is below the threshold, we look for the next one
	if currentFDR < targetFDR && probArray[len(probArray)-1] != currentTopPepProb {

		// test if the next protein block surpasses the threshold by 10%
		thresh := currentFDR + (0.01 * currentFDR)

		if FDRMap[probArray[probIndex+1]] <= thresh {

			probList[probArray[probIndex+1]] = 0

			minProb = probArray[probIndex+1]
			calcFDR = FDRMap[probArray[probIndex+1]]

		}
	}

	// for inspections
	// fmt.Println("index ", probIndex, probArray[probIndex], "minProb ", minProb, "calcFDR ", calcFDR)

	// retain only the qualified protein identifications
	var finalList id.ProtIDList
	decoys = 0
	targets = 0

	for i := range list {
		if list[i].TopPepProb >= currentTopPepProb {

			finalList = append(finalList, list[i])

			if cla.IsDecoyProtein(list[i], p.DecoyTag) {
				decoys++
			} else {
				targets++
			}
		}
	}

	msg := fmt.Sprintf("Converged to %.2f %% FDR with %0.f Proteins", (calcFDR * 100), targets)
	logrus.WithFields(logrus.Fields{
		"decoy":     decoys,
		"total":     (targets + decoys),
		"threshold": minProb,
	}).Info(msg)

	return finalList
}

func computeProteinQvalue(list id.ProtIDList, decoyTag string) map[float64]float64 {

	var targets float64
	var decoys float64

	// Sort by TopPepProb descending with a deterministic secondary key on
	// ties (ProteinName). Without the tie-breaker, Go's non-stable sort and
	// upstream map iteration would randomize the order of equally-scored
	// entries, causing non-reproducible FDR values below.
	sort.Slice(list, func(i, j int) bool {
		if list[i].TopPepProb != list[j].TopPepProb {
			return list[i].TopPepProb > list[j].TopPepProb
		}
		return list[i].ProteinName < list[j].ProteinName
	})

	// Build the TopPepProb -> FDR map using cumulative counts at the END of
	// each probability tier (i.e. counts over ALL entries with TopPepProb
	// >= p). Recording the value at the last position of the tier, rather
	// than the first, makes the FDR invariant to the relative order of tied
	// entries.
	var probFDRMap = make(map[float64]float64)

	// compute FDR and put it to probFDRMap
	limit := len(list)
	for i := 0; i < limit; i++ {
		protID := list[i]

		if cla.IsDecoyProtein(list[i], decoyTag) {
			decoys++
		} else {
			targets++
		}

		if i == limit-1 || list[i+1].TopPepProb != protID.TopPepProb {
			if targets > 0 {
				probFDRMap[protID.TopPepProb] = decoys / targets
			} else {
				probFDRMap[protID.TopPepProb] = 1
			}
		}
	}

	// create a TopPepProb-to-Qvalue map, FDRMap (key: TopPepProb, value: Qvalue)
	minFDR := probFDRMap[list[limit-1].TopPepProb]
	list[limit-1].Qvalue = minFDR

	var FDRMap = make(map[float64]float64)
	FDRMap[list[limit-1].TopPepProb] = probFDRMap[list[limit-1].TopPepProb]

	for i := limit - 2; i >= 0; i-- {
		if probFDRMap[list[i].TopPepProb] < minFDR {
			minFDR = probFDRMap[list[i].TopPepProb]
		}
		list[i].Qvalue = minFDR

		_, ok := FDRMap[list[i].TopPepProb]
		if !ok {
			FDRMap[list[i].TopPepProb] = list[i].Qvalue
		}

	}

	return FDRMap
}

// sequentialFDRControl estimates FDR levels by applying a second filter where all
// proteins from the protein filtered list are matched against filtered PSMs
func sequentialFDRControl(pep id.PepIDList, pro id.ProtIDList, psm, peptide, ion float64, first groupThresholds, grouped bool, decoyTag string) {

	extPep := extractPSMfromPepXML("sequential", pep, pro)

	// organize enties by score (probability or expectation)
	sort.Sort(extPep)

	uniqPsms := GetUniquePSMs(extPep)
	uniqPeps := GetUniquePeptides(extPep)
	uniqIons := getUniquePeptideIons(extPep)

	if n := scoreAsTheFirstPass(uniqPeps, first.scoredOn); n > 0 {
		logrus.WithField("peptides", n).Info("Scoring peptides on the PSM the first pass scored them on, which failed the PSM FDR of its group while another form passed in its own")
	}

	logrus.WithFields(logrus.Fields{
		"psms":     len(uniqPsms),
		"peptides": len(uniqPeps),
		"ions":     len(uniqIons),
	}).Info("Applying sequential FDR estimation")

	var filteredPSM, filteredPeptides, filteredIons id.PepIDListPtrs

	if grouped {
		// each group is filtered on its own here too, and no lower than the threshold it
		// converged to in the first pass, so that the sequential estimation does not pull a
		// group back up to a threshold the whole data set shares
		filteredPSM, _ = filterByGroup(uniqPsms, psm, "PSM", decoyTag, zeroBounds(first.psm))
		filteredPeptides, _ = filterByGroup(uniqPeps, peptide, "Peptide", decoyTag, first.peptide)
		filteredIons, _ = filterByGroup(uniqIons, ion, "Ion", decoyTag, first.ion)
	} else {
		filteredPSM, _ = PepXMLFDRFilter(uniqPsms, psm, "PSM", decoyTag, "", 0)
		filteredPeptides, _ = PepXMLFDRFilter(uniqPeps, peptide, "Peptide", decoyTag, "", first.peptide[""])
		filteredIons, _ = PepXMLFDRFilter(uniqIons, ion, "Ion", decoyTag, "", first.ion[""])
	}

	// a PSM or an ion is reported only if its peptide passed the peptide FDR above
	filteredPSM, filteredIons = gateByPeptides(filteredPSM, filteredIons, filteredPeptides)

	wg := sync.WaitGroup{}
	wg.Add(3)
	go func() { defer wg.Done(); filteredPSM.Serialize("psm") }()
	go func() { defer wg.Done(); filteredPeptides.Serialize("pep") }()
	go func() { defer wg.Done(); filteredIons.Serialize("ion") }()
	wg.Wait()

}

// gateByPeptides keeps the PSMs and the ions whose peptide, the stripped sequence of the
// pepXML, is one of peptides. With group FDR a sequence is scored in the group of its best PSM
// only, and once it passes there every form of it is kept, whatever its group: a phosphorylated
// PSM of a sequence that passed unmodified is kept, having passed the PSM FDR of the rare group
// on its own. The FDR thresholds of the PSMs and the ions are computed before this gate, which
// only removes entries from their lists
func gateByPeptides(psms, ions, peptides id.PepIDListPtrs) (id.PepIDListPtrs, id.PepIDListPtrs) {

	passed := make(map[string]struct{}, len(peptides))
	for _, i := range peptides {
		passed[i.Peptide] = struct{}{}
	}

	keep := func(list id.PepIDListPtrs) (id.PepIDListPtrs, int) {
		kept := make(id.PepIDListPtrs, 0, len(list))
		for _, i := range list {
			if _, ok := passed[i.Peptide]; ok {
				kept = append(kept, i)
			}
		}
		return kept, len(list) - len(kept)
	}

	keptPSMs, removedPSMs := keep(psms)
	keptIons, removedIons := keep(ions)

	logrus.WithFields(logrus.Fields{
		"psms": removedPSMs,
		"ions": removedIons,
	}).Info("Removed PSMs and ions whose peptide did not pass the peptide FDR")

	return keptPSMs, keptIons
}

// twoDFDRFilter estimates FDR levels by applying a second filter by regenerating
// a protein list with decoys from protXML and pepXML.
func twoDFDRFilter(pep id.PepIDList, pro id.ProtIDList, psm, peptide, ion float64, grouped bool, decoyTag string) {

	// filter protein list at given FDR level and regenerate protein list by adding pairing decoys
	//logrus.Info("Creating mirror image from filtered protein list")
	mirrorProteinList := mirrorProteinList(pro, decoyTag)

	// get new protein list profile
	//logrus.Info(protxml.ProteinProfileWithList(mirrorProteinList, pa.Tag, pa.Con))
	t, d := proteinProfileWithList(mirrorProteinList, decoyTag)
	logrus.WithFields(logrus.Fields{
		"target": t,
		"decoy":  d,
	}).Info("2D FDR estimation: Protein mirror image")

	// get PSM from the original pepXML using protein REGENERATED protein list, using protein names
	extPep := extractPSMfromPepXML("2d", pep, mirrorProteinList)

	// organize enties by score (probability or expectation)
	sort.Sort(extPep)

	uniqPsms := GetUniquePSMs(extPep)
	uniqPeps := GetUniquePeptides(extPep)
	uniqIons := getUniquePeptideIons(extPep)

	logrus.WithFields(logrus.Fields{
		"psms":     len(uniqPsms),
		"peptides": len(uniqPeps),
		"ions":     len(uniqIons),
	}).Info("Second filtering results")

	var filteredPSM, filteredPeptides, filteredIons id.PepIDListPtrs

	if grouped {
		filteredPSM, _ = filterByGroup(uniqPsms, psm, "PSM", decoyTag, nil)
		filteredPeptides, _ = filterByGroup(uniqPeps, peptide, "Peptide", decoyTag, nil)
		filteredIons, _ = filterByGroup(uniqIons, ion, "Ion", decoyTag, nil)
	} else {
		filteredPSM, _ = PepXMLFDRFilter(uniqPsms, psm, "PSM", decoyTag, "")
		filteredPeptides, _ = PepXMLFDRFilter(uniqPeps, peptide, "Peptide", decoyTag, "")
		filteredIons, _ = PepXMLFDRFilter(uniqIons, ion, "Ion", decoyTag, "")
	}

	filteredPSM.Serialize("psm")
	filteredPeptides.Serialize("pep")
	filteredIons.Serialize("ion")
}

// mirrorProteinList takes a filtered list and regenerate the correspondedn decoys
func mirrorProteinList(p id.ProtIDList, decoyTag string) id.ProtIDList {

	var targets = make(map[string]uint8)
	var decoys = make(map[string]uint8)

	// get filtered list
	var list id.ProtIDList
	for _, i := range p {
		if !cla.IsDecoyProtein(i, decoyTag) {
			list = append(list, i)
		}
	}

	// get the list of identified taget proteins
	for _, i := range p {
		if cla.IsDecoy(i.ProteinName, decoyTag) {
			decoys[i.ProteinName] = 0
		} else {
			targets[i.ProteinName] = 0
		}
	}

	// collect all original protein ids in case we need to put them on mirror list
	var refMap = make(map[string]id.ProteinIdentification)
	for _, i := range p {
		refMap[i.ProteinName] = i
	}

	// add decoys correspondent to the given targets.
	// first check if the opposite list doesn't have an entry already.
	// if not, search for the mirror entry on the original list, if found
	// move it to the mirror list, otherwise add fake entry.
	for _, k := range list {
		decoy := decoyTag + k.ProteinName
		v, ok := refMap[decoy]
		if ok {
			list = append(list, v)
		} else {
			var pt id.ProteinIdentification
			pt.ProteinName = decoy
			list = append(list, pt)
		}
	}

	return list
}
