package fil

import (
	"fmt"
	"math"
	"os"
	"path/filepath"
	"regexp"
	"slices"
	"strconv"
	"strings"

	"github.com/Nesvilab/philosopher/lib/dat"
	"github.com/Nesvilab/philosopher/lib/id"
	"github.com/Nesvilab/philosopher/lib/mod"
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

// A delta mass outside this window is a modification the search did not write on a residue:
// a mass offset it left on the precursor, a glycan among them. Inside the window sits the
// unmodified peptide, together with the isotope errors of up to three 13C that a search
// tolerates, so no delta mass in it is read as a modification.
const (
	unassignedDeltaMassLow  = -1.5
	unassignedDeltaMassHigh = 3.5

	// How far an unassigned delta mass may sit from the mass of a --mods entry and still be
	// taken for it. A delta mass is measured, so it carries the precursor mass error of a
	// few ppm, an order below the mass differences that tell two modifications apart.
	unassignedDeltaMassTolerance = 0.01
)

// siteMassTolerance is how far, in Da, the mass of a modification on a site may sit from the mass
// --mods names there and still be that modification. Both are the same stated mass, written by
// different programs: a pepXML header is read into four decimals by cutting the fifth, where
// --mods usually carries a rounded one, PTMProphet writes the header from constants of its own,
// and the mass of a site with a fixed modification is a sum. Those differences stay below 0.002
// Da, and the closest two modifications of one residue, phospho and sulfo, are 0.0095 Da apart.
const siteMassTolerance = 0.002

// groupOff are the values that ask for no grouping at all. --group was a boolean before it
// took variables, so a configuration file written for an earlier version carries one of them
// and has to go on meaning there what it meant then.
var groupOff = []string{"none", "false", "no", "off", "0"}

// groupOn are the values an earlier --group was turned on with. The variable the grouping ran
// on was MSFragger's to pick then, so none of them can be translated into one of the names
// that replace them, and they are refused with those names.
var groupOn = []string{"true", "yes", "on", "1"}

// ParseGroupVariables reads the value of filter --group: a comma-separated list of the
// group FDR variables, in any order and any case. It returns them deduplicated and in
// GroupVariables order, empty when no grouping was asked for.
func ParseGroupVariables(spec string) ([]string, error) {

	var vars []string

	for _, raw := range strings.Split(spec, ",") {

		v := strings.ToLower(strings.TrimSpace(raw))
		if len(v) == 0 || slices.Contains(groupOff, v) {
			continue
		}

		if slices.Contains(groupOn, v) {
			return nil, fmt.Errorf("group FDR variable %q: --group no longer takes a boolean, it takes a comma-separated list of %s", strings.TrimSpace(raw), strings.Join(GroupVariables, ", "))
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

// CheckGroupMethod returns an error when filter cannot run as asked: when group, the value of
// --group, is not one ParseGroupVariables reads, or when it asks for a group FDR that filter
// would run with the 2D method, which does not support it. Filter runs the 2D method without
// --sequential when it is given --2d or a protXML, the 2D method being the default with one.
// The group FDR runs with --sequential, or without a protXML.
func CheckGroupMethod(group, protXML string, twoD, sequential bool) error {

	vars, err := ParseGroupVariables(group)
	if err != nil {
		return err
	}

	if len(vars) == 0 || sequential || (!twoD && len(protXML) == 0) {
		return nil
	}

	if twoD {
		return fmt.Errorf("the group FDR (--group %s) does not work with the 2D filter (--2d): use --sequential instead, or remove --group", strings.Join(vars, ","))
	}

	return fmt.Errorf("the group FDR (--group %s) does not work with the 2D filter, which filter runs when it is given a protXML without --sequential: add --sequential, or remove --group", strings.Join(vars, ","))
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

// AssignProteinEvidence gives every PSM the lowest PE= value among the target proteins its
// peptide maps to, the protein of the search hit and the alternative proteins alike. A peptide
// that maps to a target protein is a target, so a decoy protein it also maps to does not count:
// its PE= is the one of the target it was reversed from, and would file a peptide found only in
// a PE=2 target under PE=1 because some reversed PE=1 protein happens to hold the same sequence.
// A peptide mapping to decoys only takes the lowest PE= among them. Before, every protein counted,
// the way MSFragger's XMLWriter.getGroup was taken to assign group_variable = 2, so for the
// peptides a target and a decoy share the two may now differ. decoyTag is the decoy prefix;
// empty, every protein counts as a target. A peptide whose proteins carry no PE= gets
// id.NoProteinEvidence.
func AssignProteinEvidence(p id.PepIDListPtrs, pe map[string]int32, decoyTag string) {

	// the proteins a peptide maps to are the same wherever it was identified, as they are
	// in MSFragger, which keys its own protein sets by the peptide sequence
	lowestFor := make(map[string]int32)

	isDecoy := func(protein string) bool {
		return len(decoyTag) > 0 && strings.HasPrefix(protein, decoyTag)
	}

	for _, psm := range p {

		if v, ok := lowestFor[psm.Peptide]; ok {
			psm.ProteinEvidence = v
			continue
		}

		hasTarget := !isDecoy(psm.Protein)
		for protein := range psm.AlternativeProteins {
			if !isDecoy(protein) {
				hasTarget = true
			}
		}

		lowest := id.NoProteinEvidence
		consider := func(protein string) {
			if hasTarget && isDecoy(protein) {
				return
			}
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
// mods is the value of --mods, the modifications GroupMods counts as common, and declared holds
// the modifications the pepXML headers declare, which is where the fixed ones are read from.
func AssignGroups(p id.PepIDListPtrs, vars []string, mods string, declared mod.Modifications) {

	common := parseModList(mods)
	common.fixed = fixedMasses(declared)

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
// rare as soon as it carries one modification that common does not name, common when every
// modification it carries is named there, and unmodified when it carries none. Two kinds of
// modification count: a variable one the search wrote on a residue, and a delta mass it left
// unassigned, which is what --delta used to group on. An unassigned mass has no site, so its
// mass is all there is to meet a --mods entry on. Fixed modifications are not counted.
func modificationProfile(psm *id.PeptideIdentification, common commonMods) string {

	var isCommon, isRare bool

	for _, i := range psm.Modifications.IndexSlice {

		if !i.Variable {
			continue
		}

		if common.names(i.AminoAcid, i.MassDiff) {
			isCommon = true
		} else {
			isRare = true
		}
	}

	if psm.Massdiff < unassignedDeltaMassLow || psm.Massdiff > unassignedDeltaMassHigh {
		if common.weighs(psm.Massdiff) {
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

// commonMods is the --mods list in the two shapes the modification profile reads it in: the
// masses named on each site, which a modification the search assigned is looked up in, and all
// the masses on their own, which is all an unassigned delta mass can be matched against. fixed
// holds the masses of the fixed modifications of each site. The sites are spelled as modSite
// spells them.
type commonMods struct {
	bySite map[string][]float64
	masses []float64
	fixed  map[string][]float64
}

// names tells whether --mods holds the modification of this site and this mass. On a site that
// also has a fixed modification, MSFragger 4.5 and later state the whole mass of the site, fixed
// and variable together, where earlier versions stated the variable one alone, and --mods can be
// written either way. So the mass is looked up as it stands and without the fixed modification. A
// terminus can have two fixed masses, with and without the one of the protein terminus.
func (c commonMods) names(site string, mass float64) bool {

	site = modSite(site)
	named := c.bySite[site]

	if holdsMass(named, mass, siteMassTolerance) {
		return true
	}

	for _, f := range c.fixed[site] {
		if holdsMass(named, mass-f, siteMassTolerance) {
			return true
		}
	}

	return false
}

// weighs tells whether --mods holds a modification of this mass, whichever site it named it
// on. It is how an unassigned delta mass, which never includes a fixed modification, meets the
// list.
func (c commonMods) weighs(mass float64) bool {
	return holdsMass(c.masses, mass, unassignedDeltaMassTolerance)
}

// holdsMass tells whether one of masses sits within tolerance of mass.
func holdsMass(masses []float64, mass, tolerance float64) bool {
	return slices.ContainsFunc(masses, func(m float64) bool {
		return math.Abs(mass-m) <= tolerance
	})
}

// fixedMasses returns the masses of the fixed modifications among declared, by site.
func fixedMasses(declared mod.Modifications) map[string][]float64 {

	fixed := make(map[string][]float64)

	for _, m := range declared.Index {
		if !m.Variable {
			site := modSite(m.AminoAcid)
			fixed[site] = append(fixed[site], m.MassDiff)
		}
	}

	return fixed
}

// parseModList reads the value of --mods, a comma-separated list of <site>:<mass> entries. An
// entry that is not one names no modification.
func parseModList(mods string) commonMods {

	set := commonMods{bySite: make(map[string][]float64)}

	for _, raw := range strings.Split(mods, ",") {

		site, mass, ok := strings.Cut(raw, ":")
		if !ok {
			continue
		}

		v, err := strconv.ParseFloat(strings.TrimSpace(mass), 64)
		if err != nil {
			continue
		}

		site = modSite(strings.TrimSpace(site))
		set.bySite[site] = append(set.bySite[site], v)
		set.masses = append(set.masses, v)
	}

	return set
}

// modSite spells the site of a modification, the terminal ones written n and c, so that a
// --mods entry and the modification of a PSM meet in the same spelling.
func modSite(site string) string {

	switch site {
	case "N-term", "n-term":
		return "n"
	case "C-term", "c-term":
		return "c"
	}

	return site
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
