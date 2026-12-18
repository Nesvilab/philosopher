package qua

import (
	"testing"

	"github.com/Nesvilab/philosopher/lib/mzn"
	"github.com/Nesvilab/philosopher/lib/rep"
)

// testSpectrum is a spectrum as mzn.Read numbers it from a scan=N ID at index N: index and scan N, and the
// scan and index of its precursor scan, which stay empty when the precursor names no spectrum
func testSpectrum(n, level, parent string, mz, intensity []float64) mzn.Spectrum {

	var s mzn.Spectrum

	s.Index = n
	s.Scan = n
	s.Level = level
	s.Precursor.ParentScan = parent
	s.Precursor.ParentIndex = parent
	s.Precursor.ChargeState = 2
	s.Precursor.TargetIon = 500.25
	s.Precursor.IsolationWindowLowerOffset = 0.7
	s.Precursor.IsolationWindowUpperOffset = 0.7
	s.Mz.DecodedStream = mz
	s.Intensity.DecodedStream = intensity

	return s
}

// an MS2 scan whose precursor names no spectrum gets purity 0, and not that of MS1 scan 0, the
// number a scan=0 ID gives
func TestIonPurityUnresolvedPrecursor(t *testing.T) {

	ms1Mz := []float64{500.0, 500.25, 500.75, 501.0}
	ms1Int := []float64{100, 1000, 500, 800}

	var mz mzn.MsData
	mz.Spectra = mzn.Spectra{
		testSpectrum("0", "1", "", ms1Mz, ms1Int),
		testSpectrum("1", "2", "", nil, nil),
		testSpectrum("2", "1", "", ms1Mz, ms1Int),
		testSpectrum("3", "2", "2", nil, nil),
	}

	evi := []rep.PSMEvidence{
		{Spectrum: "synthetic.00001.00001.2"},
		{Spectrum: "synthetic.00003.00003.2"},
	}

	evi = calculateIonPurity("", "", mz, evi)

	if evi[0].Purity != 0 {
		t.Errorf("%s: purity is %v, want 0", evi[0].Spectrum, evi[0].Purity)
	}

	// the same MS1 peaks give a purity to the MS2 scan whose precursor is MS1 scan 2
	if evi[1].Purity <= 0 {
		t.Errorf("%s: purity is %v, want more than 0", evi[1].Spectrum, evi[1].Purity)
	}
}

// an MS3 scan whose precursor names no spectrum gives its reporter ions to no MS2 scan, and not to
// MS2 scan 0, the number a scan=0 ID gives
func TestLabelsMS3UnresolvedPrecursor(t *testing.T) {

	reporterMz := []float64{126.127726, 127.124761}
	reporterInt := []float64{10, 20}

	var mz mzn.MsData
	mz.Spectra = mzn.Spectra{
		testSpectrum("0", "2", "", nil, nil),
		testSpectrum("1", "3", "", reporterMz, reporterInt),
		testSpectrum("2", "2", "", nil, nil),
		testSpectrum("3", "3", "2", reporterMz, reporterInt),
	}

	labels := prepareLabelStructureWithMS3("", "", "tmt", "10", 20, mz)

	if l, ok := labels["00000"]; ok {
		t.Errorf("MS2 scan 0 has the reporter ions of MS3 scan %s", l.Scan)
	}

	if _, ok := labels["00002"]; !ok {
		t.Errorf("MS2 scan 2 has no reporter ions, want those of MS3 scan 00003")
	}
}
