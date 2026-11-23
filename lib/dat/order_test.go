package dat

import (
	"fmt"
	"os"
	"reflect"
	"runtime"
	"strings"
	"testing"

	"github.com/Nesvilab/philosopher/lib/sys"
)

// Records restored from the database bin come back in FASTA order, however the chunks were
// spread over the workers. Later steps take the first or last record that matches a protein,
// so a changing order changed protein annotations from run to run.
func TestProcessDBAndSerialize_FASTAOrder(t *testing.T) {

	defer runtime.GOMAXPROCS(runtime.GOMAXPROCS(4))

	t.Chdir(t.TempDir())
	os.Mkdir(sys.MetaDir(), sys.FilePermission())

	const n = 5*fastaChunkSize + 123
	var b strings.Builder
	for i := 0; i < n; i++ {
		fmt.Fprintf(&b, ">sp|P%06d|PROT%d_HUMAN Protein %d OS=Homo sapiens OX=9606 GN=G%d PE=1 SV=1\nPEPTIDEK\n", i, i, i, i)
	}
	if e := os.WriteFile("db.fas", []byte(b.String()), sys.FilePermission()); e != nil {
		t.Fatal(e)
	}

	for run := 0; run < 3; run++ {

		d := New()
		d.ProcessDBAndSerialize("db.fas", "rev_", false)
		d.Serialize()

		var r Base
		r.Restore()

		if len(r.Records) != n {
			t.Fatalf("run %d: %d records restored, want %d", run, len(r.Records), n)
		}
		for i, rec := range r.Records {
			if want := fmt.Sprintf("P%06d", i); rec.ID != want {
				t.Fatalf("run %d: record %d is %s, want %s", run, i, rec.ID, want)
			}
		}
	}
}

func TestPartRanges(t *testing.T) {

	const c = fastaChunkSize

	tests := []struct {
		name string
		d    Base
		want [][][2]int
	}{
		{
			name: "chunks dealt in turn",
			d:    Base{RecordsLen: 3*c + 5, NParts: 2, PartsLen: []int{2 * c, c + 5}},
			want: [][][2]int{{{0, c}, {2 * c, 3 * c}}, {{c, 2 * c}, {3 * c, 3*c + 5}}},
		},
		{
			name: "fewer chunks than parts",
			d:    Base{RecordsLen: 10, NParts: 3, PartsLen: []int{10, 0, 0}},
			want: [][][2]int{{{0, 10}}, nil, nil},
		},
		{
			name: "earlier layout, one block per part",
			d:    Base{RecordsLen: 3*c + 5, NParts: 2, PartsLen: []int{c + 5, 2 * c}},
			want: [][][2]int{{{0, c + 5}}, {{c + 5, 3*c + 5}}},
		},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			if got := tt.d.partRanges(); !reflect.DeepEqual(got, tt.want) {
				t.Errorf("partRanges() = %v, want %v", got, tt.want)
			}
		})
	}
}
