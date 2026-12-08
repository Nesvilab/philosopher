package pip

import (
	"bytes"
	"os"
	"path/filepath"
	"testing"
)

// The pipeline configuration template lives twice: philosopher.yml in the repository root,
// where it is edited, and the copy bindata embeds, which is the one pipeline --print writes
// and the only one a user ever sees. Editing the first without rebuilding the second leaves
// the template short of whatever was added, with nothing to say so.
func TestEmbeddedParameterFileMatchesTheRepository(t *testing.T) {

	path := filepath.Join("..", "..", "philosopher.yml")

	want, err := os.ReadFile(path)
	if err != nil {
		t.Skipf("%s is not readable from the package directory: %v", path, err)
	}

	got, err := Asset("philosopher.yml")
	if err != nil {
		t.Fatalf("Asset(philosopher.yml): %v", err)
	}

	// the two are compared without their line endings: the embedded copy carries the ones of
	// the machine that generated it, the checkout the ones of the machine that cloned it
	lines := func(b []byte) [][]byte {
		return bytes.Split(bytes.ReplaceAll(b, []byte("\r\n"), []byte("\n")), []byte("\n"))
	}

	g, w := lines(got), lines(want)

	for i := range max(len(g), len(w)) {
		var gl, wl []byte
		if i < len(g) {
			gl = g[i]
		}
		if i < len(w) {
			wl = w[i]
		}
		if !bytes.Equal(gl, wl) {
			t.Fatalf("the embedded template and %s differ at line %d:\n embedded: %q\n     file: %q\nrebuild lib/pip/bindata.go from philosopher.yml", path, i+1, gl, wl)
		}
	}
}
