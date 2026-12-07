package fil

import (
	"fmt"
	"os"
	"path/filepath"
	"regexp"
	"slices"
	"strconv"
	"strings"

	"github.com/Nesvilab/philosopher/lib/dat"
	"github.com/Nesvilab/philosopher/lib/id"
	"github.com/Nesvilab/philosopher/lib/sys"
	"github.com/Nesvilab/philosopher/lib/uti"

	"github.com/sirupsen/logrus"
)

// The variables filter --group accepts, one or more of them, to stratify the FDR filtering.
const (
	// GroupNTT groups by the number of enzymatic termini of the peptide, the num_tol_term
	// of the pepXML, which is the "Number of Enzymatic Termini" column of psm.tsv.
	GroupNTT = "ntt"

	// GroupPE groups by the Protein Evidence class of the peptide, the "Protein Evidence
	// Class" column of psm.tsv.
	GroupPE = "pe"

	// GroupMods groups by the modification profile of the PSM: unmodified, carrying only
	// modifications named by --mods (common), or carrying any other one (rare).
	GroupMods = "mods"
)

// GroupVariables is the canonical order the variables are combined in, so that
// --group mods,ntt and --group ntt,mods label their groups the same way.
var GroupVariables = []string{GroupNTT, GroupPE, GroupMods}

// The modification profiles GroupMods splits the PSMs into.
const (
	modsUnmodified = "unmodified"
	modsCommon     = "common"
	modsRare       = "rare"
)

// ParseGroupVariables reads the value of filter --group: a comma-separated list of the
// group FDR variables, in any order and any case. It returns them deduplicated and in
// GroupVariables order, empty when no grouping was asked for.
func ParseGroupVariables(spec string) ([]string, error) {

	var vars []string

	for _, raw := range strings.Split(spec, ",") {

		v := strings.ToLower(strings.TrimSpace(raw))
		if len(v) == 0 || v == "none" {
			continue
		}

		if !slices.Contains(GroupVariables, v) {
			return nil, fmt.Errorf("unknown group FDR variable %q: --group takes a comma-separated list of %s", strings.TrimSpace(raw), strings.Join(GroupVariables, ", "))
		}

		if !slices.Contains(vars, v) {
			vars = append(vars, v)
		}
	}

	slices.SortFunc(vars, func(a, b string) int {
		return slices.Index(GroupVariables, a) - slices.Index(GroupVariables, b)
	})

	return vars, nil
}

// proteinExistence matches the PE= tag of a FASTA header exactly as MSFragger's
// XMLWriter.patternPE does, so that both read the same Protein Evidence out of a database.
var proteinExistence = regexp.MustCompile(` PE=(\d+)`)

// ProteinEvidenceMap reads the database and returns the PE= value of every protein whose
// header carries one, keyed by the protein name as the pepXML spells it. dbBin is the
// directory holding .meta/db.bin, the working directory when empty. It returns nothing when
// there is no database to read.
func ProteinEvidenceMap(dbBin string) map[string]int32 {

	path := sys.DBBin()
	if len(dbBin) > 0 {
		path = filepath.Join(dbBin, sys.DBBin())
	}

	if _, err := os.Stat(path); err != nil {
		logrus.Warn("No database found at ", path, ", leaving the Protein Evidence class empty")
		return nil
	}

	var dtb dat.Base
	if len(dbBin) == 0 {
		dtb.Restore()
	} else {
		dtb.RestoreWithPath(dbBin)
	}

	pe := make(map[string]int32, len(dtb.Records))

	for _, r := range dtb.Records {
		m := proteinExistence.FindStringSubmatch(r.OriginalHeader)
		if m == nil {
			continue
		}
		v, err := strconv.ParseInt(m[1], 10, 32)
		if err != nil || int32(v) == id.NoProteinEvidence {
			continue
		}
		pe[r.PartHeader] = int32(v)
	}

	return pe
}

// AssignProteinEvidence gives every PSM the lowest PE= value among the proteins its peptide
// maps to, the protein of the search hit and the alternative proteins alike. That is the
// group MSFragger's XMLWriter.getGroup assigns for group_variable = 2. A peptide whose
// proteins carry no PE= gets id.NoProteinEvidence.
func AssignProteinEvidence(p id.PepIDListPtrs, pe map[string]int32) {

	// the proteins a peptide maps to are the same wherever it was identified, as they are
	// in MSFragger, which keys its own protein sets by the peptide sequence
	lowestFor := make(map[string]int32)

	for _, psm := range p {

		if v, ok := lowestFor[psm.Peptide]; ok {
			psm.ProteinEvidence = v
			continue
		}

		lowest := id.NoProteinEvidence
		consider := func(protein string) {
			if v, ok := pe[protein]; ok && (lowest == id.NoProteinEvidence || v < lowest) {
				lowest = v
			}
		}

		consider(psm.Protein)
		for protein := range psm.AlternativeProteins {
			consider(protein)
		}

		lowestFor[psm.Peptide] = lowest
		psm.ProteinEvidence = lowest
	}
}

// AssignGroups labels every PSM with the group it belongs to, the combination of the values
// its vars take, and stores the label on the PSM for the filtering and the reports to read.
// mods is the value of --mods, the modifications GroupMods counts as common.
func AssignGroups(p id.PepIDListPtrs, vars []string, mods string) {

	common := parseModList(mods)

	for _, psm := range p {

		parts := make([]string, 0, len(vars))

		for _, v := range vars {
			switch v {
			case GroupNTT:
				parts = append(parts, "NTT="+strconv.Itoa(int(psm.NumberOfEnzymaticTermini)))
			case GroupPE:
				parts = append(parts, "PE="+id.ProteinEvidenceLabel(psm.ProteinEvidence))
			case GroupMods:
				parts = append(parts, "Mods="+modificationProfile(psm, common))
			}
		}

		psm.Class = strings.Join(parts, "|")
	}
}

// modificationProfile tells which of the three modification groups a PSM falls in: it is
// rare as soon as it carries one variable modification that common does not name, common
// when every variable modification it carries is named there, and unmodified when it
// carries none. Fixed modifications are not counted.
func modificationProfile(psm *id.PeptideIdentification, common map[string]struct{}) string {

	var isCommon, isRare bool

	for _, i := range psm.Modifications.IndexSlice {

		if !i.Variable {
			continue
		}

		if _, ok := common[modKey(i.AminoAcid, i.MassDiff)]; ok {
			isCommon = true
		} else {
			isRare = true
		}
	}

	switch {
	case isRare:
		return modsRare
	case isCommon:
		return modsCommon
	default:
		return modsUnmodified
	}
}

// parseModList reads the value of --mods, a comma-separated list of <site>:<mass> entries.
func parseModList(mods string) map[string]struct{} {

	set := make(map[string]struct{})

	for _, raw := range strings.Split(mods, ",") {

		entry := strings.TrimSpace(raw)
		if len(entry) == 0 {
			continue
		}

		site, mass, ok := strings.Cut(entry, ":")
		if !ok {
			set[entry] = struct{}{}
			continue
		}

		v, err := strconv.ParseFloat(strings.TrimSpace(mass), 64)
		if err != nil {
			set[entry] = struct{}{}
			continue
		}

		set[modKey(strings.TrimSpace(site), v)] = struct{}{}
	}

	return set
}

// modKey names a modification by its site and mass, the terminal sites written n and c, so
// that a --mods entry and the modification of a PSM meet in the same spelling.
func modKey(site string, mass float64) string {

	switch site {
	case "N-term", "n-term":
		site = "n"
	case "C-term", "c-term":
		site = "c"
	}

	return fmt.Sprintf("%s:%.4f", site, mass)
}

// groupsOf splits the entries by the group AssignGroups labelled them with, keeping the keys
// they are held under, and returns the labels in sorted order.
func groupsOf(input map[string]id.PepIDListPtrs) ([]string, map[string]map[string]id.PepIDListPtrs) {

	groups := make(map[string]map[string]id.PepIDListPtrs)

	for k, v := range input {

		if len(v) == 0 {
			continue
		}

		if groups[v[0].Class] == nil {
			groups[v[0].Class] = make(map[string]id.PepIDListPtrs)
		}
		groups[v[0].Class][k] = v
	}

	return uti.SortedKeys(groups), groups
}
