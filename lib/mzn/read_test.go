package mzn

import (
	"fmt"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

// testSpectrum is a spectrum of a synthetic mzML file: hasPrecursor writes a precursor, which
// names the spectrum ref when ref is not empty
type testSpectrum struct {
	id           string
	level        int
	hasPrecursor bool
	ref          string
}

// writeTestMzML writes the spectra as an indexedmzML file holding what Read needs, and returns
// its path
func writeTestMzML(t *testing.T, spectra []testSpectrum) string {

	t.Helper()

	var b strings.Builder

	b.WriteString(`<?xml version="1.0" encoding="utf-8"?>
<indexedmzML xmlns="http://psi.hupo.org/ms/mzml">
  <mzML xmlns="http://psi.hupo.org/ms/mzml" id="synthetic" version="1.1.0">
    <softwareList count="1">
      <software id="synthetic" version="1.0"/>
    </softwareList>
    <run id="synthetic">
`)
	fmt.Fprintf(&b, "      <spectrumList count=\"%d\">\n", len(spectra))

	for i, s := range spectra {
		fmt.Fprintf(&b, "        <spectrum index=\"%d\" id=\"%s\" defaultArrayLength=\"0\">\n", i, s.id)
		fmt.Fprintf(&b, "          <cvParam cvRef=\"MS\" accession=\"MS:1000511\" name=\"ms level\" value=\"%d\"/>\n", s.level)
		fmt.Fprintf(&b, "          <scanList count=\"1\"><scan><cvParam cvRef=\"MS\" accession=\"MS:1000016\" name=\"scan start time\" value=\"%d.5\"/></scan></scanList>\n", i)
		if s.hasPrecursor {
			b.WriteString("          <precursorList count=\"1\">\n")
			if s.ref != "" {
				fmt.Fprintf(&b, "            <precursor spectrumRef=\"%s\">\n", s.ref)
			} else {
				b.WriteString("            <precursor>\n")
			}
			b.WriteString(`              <isolationWindow><cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="500.25"/></isolationWindow>
              <selectedIonList count="1"><selectedIon>
                <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="500.25"/>
                <cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2"/>
              </selectedIon></selectedIonList>
            </precursor>
          </precursorList>
`)
		}
		b.WriteString(`          <binaryDataArrayList count="2">
            <binaryDataArray encodedLength="0"><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary></binary></binaryDataArray>
            <binaryDataArray encodedLength="0"><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary></binary></binaryDataArray>
          </binaryDataArrayList>
        </spectrum>
`)
	}

	b.WriteString(`      </spectrumList>
    </run>
  </mzML>
</indexedmzML>
`)

	f := filepath.Join(t.TempDir(), "synthetic.mzML")
	if e := os.WriteFile(f, []byte(b.String()), 0644); e != nil {
		t.Fatal(e)
	}

	return f
}

// numbering is what Read gives a spectrum: its index, scan, and the scan and index of its
// precursor scan
type numbering struct {
	index, scan, parentScan, parentIndex string
}

func checkNumbering(t *testing.T, spectra []testSpectrum, want []numbering) {

	t.Helper()

	var p MsData
	p.Read(writeTestMzML(t, spectra))

	if len(p.Spectra) != len(want) {
		t.Fatalf("read %d spectra, want %d", len(p.Spectra), len(want))
	}

	for i, s := range p.Spectra {
		got := numbering{s.Index, s.Scan, s.Precursor.ParentScan, s.Precursor.ParentIndex}
		if got != want[i] {
			t.Errorf("spectrum %q: got %+v, want %+v", spectra[i].id, got, want[i])
		}
	}
}

// an index=N ID numbers the spectrum N + 1, as MSFragger does, and not its index attribute plus
// one, which differs where msconvert filtered spectra out and kept the IDs of the rest; a precursor
// spectrumRef without scan= names its precursor scan as well
func TestReadIndexIDs(t *testing.T) {

	spectra := []testSpectrum{
		{"index=0", 1, false, ""},
		{"index=2", 2, true, "index=0"},
		{"index=3", 2, true, "index=0"},
		{"index=5", 1, false, ""},
		{"index=6", 2, true, "index=5"},
	}

	want := []numbering{
		{"0", "1", "", ""},
		{"1", "3", "1", "0"},
		{"2", "4", "1", "0"},
		{"3", "6", "", ""},
		{"4", "7", "6", "3"},
	}

	checkNumbering(t, spectra, want)
}

// a filtered Thermo file keeps the native scan numbers, which its index attributes plus one are
// not; an MS3 scan takes its MS2 scan as precursor, and a precursor scan the filter removed is
// left empty
func TestReadFilteredThermo(t *testing.T) {

	const thermo = "controllerType=0 controllerNumber=1 scan="

	spectra := []testSpectrum{
		{thermo + "10", 1, false, ""},
		{thermo + "12", 2, true, thermo + "10"},
		{thermo + "13", 3, true, thermo + "12"},
		{thermo + "20", 2, true, thermo + "15"},
		{thermo + "31", 1, false, ""},
		{thermo + "35", 2, true, thermo + "31"},
	}

	want := []numbering{
		{"0", "10", "", ""},
		{"1", "12", "10", "0"},
		{"2", "13", "12", "1"},
		{"3", "20", "", ""},
		{"4", "31", "", ""},
		{"5", "35", "31", "4"},
	}

	checkNumbering(t, spectra, want)
}

// IDs whose numbers are not scan numbers take the index attribute plus one; a spectrumRef without
// scan= names its precursor scan, and one naming no spectrum of the file, or a precursor without
// spectrumRef, leaves it empty
func TestReadRefWithoutScan(t *testing.T) {

	const wiff = "sample=1 period=1 cycle=%d experiment=%d"

	spectra := []testSpectrum{
		{fmt.Sprintf(wiff, 1, 1), 1, false, ""},
		{fmt.Sprintf(wiff, 1, 2), 2, true, fmt.Sprintf(wiff, 1, 1)},
		{fmt.Sprintf(wiff, 2, 2), 2, true, fmt.Sprintf(wiff, 2, 1)},
		{fmt.Sprintf(wiff, 2, 3), 2, true, ""},
	}

	want := []numbering{
		{"0", "1", "", ""},
		{"1", "2", "1", "0"},
		{"2", "3", "", ""},
		{"3", "4", "", ""},
	}

	checkNumbering(t, spectra, want)
}
