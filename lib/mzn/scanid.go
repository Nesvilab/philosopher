package mzn

import (
	"regexp"
	"strconv"
	"strings"
)

// The native ID formats of batmass-io's ScanIdNum, with which MSFragger numbers the spectra of an
// mzML file. Java's Matcher.matches() matches the whole ID, so every pattern here is anchored.

// scanIDPattern1 holds the formats whose numbers are not the scan number: a spectrum with such an
// ID takes the fallback number.
var scanIDPattern1 = compileWholeID(
	`controllerType=[1-9] controllerNumber=1 scan=[0-9]+`,
	`controllerType=[0-9] controllerNumber=1 scan=[0-9]+ demux=[0-9]+`,
	`function=[0-9]+ process=[0-9]+ scan=[0-9]+`,                 // Waters
	`sample=[0-9]+ period=[0-9]+ cycle=[0-9]+ experiment=[0-9]+`, // WIFF
	`declaration=[0-9]+ collection=[0-9]+ scan=[0-9]+`,           // Bruker U2
	`source=[^ ]+ start=[0-9]+ end=[0-9]+`,                       // Shimadzu Biotech
	`jobRun=[0-9]+ spotLabel=[^ ]+ spectrum=[0-9]+`,              // SCIEX TOF/TOF
	`frame=[0-9]+ scan=[0-9]+ frameType=[0-9]+`,                  // UIMF
	`frame=[0-9]+ scan=[0-9]+`,                                   // Bruker TDF
)

// scanIDPattern2 holds the formats whose captured number is the scan number, highest priority
// first; for indexID, the captured number plus one.
var scanIDPattern2 = compileWholeID(
	`controllerType=0 controllerNumber=1 scan=([0-9]+)`, // Thermo
	`scan=([0-9]+)`,  // scan number only nativeID format, Bruker/Agilent YEP, Bruker BAF, Shimadzu Biotech QTOF
	`frame=([0-9]+)`, // Bruker TSF
	`([0-9]+)`,
	`spectrum=([0-9]+)`,
	`scanId=([0-9]+)`, // Agilent MassHunter
	`index=([0-9]+)`,
)

// indexID is the ID msconvert gives a spectrum of a file without native IDs, such as an MGF file:
// its position in the file, counted from 0
var indexID = scanIDPattern2[len(scanIDPattern2)-1]

// compileWholeID compiles each pattern to match a whole ID only
func compileWholeID(patterns ...string) []*regexp.Regexp {

	compiled := make([]*regexp.Regexp, len(patterns))
	for i, p := range patterns {
		compiled[i] = regexp.MustCompile(`^(?:` + p + `)$`)
	}

	return compiled
}

// trimID trims an ID as Java's String.trim does, removing every leading and trailing character
// up to the space, control characters included
func trimID(id string) string {
	return strings.TrimFunc(id, func(r rune) bool { return r <= ' ' })
}

// ScanIdNum returns the scan number of the spectrum with native ID id as MSFragger numbers it
// (batmass-io's ScanIdNum.getNumFromId): fallback when the trimmed ID has one of the formats of
// scanIDPattern1, otherwise the number the first format of scanIDPattern2 it has captures, plus
// one for index=N, which counts from 0, and fallback when it has none of them. The mzML reader passes the spectrum's index attribute plus
// one as the fallback. An empty ID takes the fallback, where batmass-io throws.
func ScanIdNum(id string, fallback int) int {

	id = trimID(id)

	if isPattern1(id) {
		return fallback
	}

	for _, p := range scanIDPattern2 {
		if match := p.FindStringSubmatch(id); match != nil {
			if n, e := strconv.Atoi(match[1]); e == nil {
				if p == indexID {
					return n + 1
				}
				return n
			}
		}
	}

	return fallback
}

// isPattern1 tells whether the trimmed ID has one of the formats of scanIDPattern1
func isPattern1(id string) bool {

	id = trimID(id)

	for _, p := range scanIDPattern1 {
		if p.MatchString(id) {
			return true
		}
	}

	return false
}
