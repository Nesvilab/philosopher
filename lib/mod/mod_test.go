package mod

import "testing"

func TestToSlice_SortedByIndex(t *testing.T) {

	m := Modifications{Index: map[string]Modification{}}
	for _, k := range []string{"M#15.9949", "C#57.0215", "n#42.0106", "S#79.9663", "K#229.1629"} {
		m.Index[k] = Modification{Index: k}
	}

	want := []string{"C#57.0215", "K#229.1629", "M#15.9949", "S#79.9663", "n#42.0106"}

	// Go visits a map in a different order on every range, so repeat to catch an unsorted result
	for run := 0; run < 20; run++ {
		s := m.ToSlice().IndexSlice
		if len(s) != len(want) {
			t.Fatalf("ToSlice returned %d modifications, want %d", len(s), len(want))
		}
		for i := range want {
			if s[i].Index != want[i] {
				t.Fatalf("run %d: ToSlice()[%d] = %s, want %s", run, i, s[i].Index, want[i])
			}
		}
	}
}
