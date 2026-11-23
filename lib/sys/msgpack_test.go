package sys

import (
	"bytes"
	"fmt"
	"os"
	"path/filepath"
	"reflect"
	"slices"
	"testing"

	"github.com/vmihailenco/msgpack/v5"
)

type ionKey struct {
	Peptide string
	Mass    float32
	Charge  uint8
}

type namedMap map[string]int

type withMaps struct {
	Names   map[string]int
	Charges map[uint8]string
	Ions    map[ionKey]float64
	Nested  map[string]map[string]bool
	Listed  []map[int]string
	Pointer *map[int]int
	Named   namedMap
	Empty   map[string]int
	Nil     map[string]int
}

func newWithMaps() *withMaps {
	v := &withMaps{
		Names:   map[string]int{},
		Charges: map[uint8]string{},
		Ions:    map[ionKey]float64{},
		Nested:  map[string]map[string]bool{},
		Listed:  []map[int]string{{}, {}},
		Pointer: &map[int]int{},
		Named:   namedMap{},
		Empty:   map[string]int{},
	}
	for i := range 200 {
		v.Names[fmt.Sprintf("sp|P%05d|PROT", i)] = i
		v.Charges[uint8(i)] = fmt.Sprint(i)
		v.Ions[ionKey{fmt.Sprintf("PEPTIDE%d", i%7), float32(i % 3), uint8(i % 5)}] = float64(i)
		v.Nested[fmt.Sprint(i%9)] = map[string]bool{fmt.Sprint(i): true, fmt.Sprint(-i): false}
		v.Listed[i%2][i] = fmt.Sprint(i)
		(*v.Pointer)[-i] = i
		v.Named[fmt.Sprint(i)] = i
	}
	return v
}

// The same data gives the same file on every run, and the file reads back to that data.
func TestSerialize_SameBytesEveryRun(t *testing.T) {

	want := newWithMaps()
	dir := t.TempDir()

	var first []byte
	for run := range 20 {
		f := filepath.Join(dir, fmt.Sprint(run))
		Serialize(want, f)

		b, e := os.ReadFile(f)
		if e != nil {
			t.Fatal(e)
		}
		if run == 0 {
			first = b
		} else if !bytes.Equal(b, first) {
			t.Fatalf("run %d wrote different bytes than run 0", run)
		}

		var got withMaps
		Restore(&got, f, false)
		if !reflect.DeepEqual(&got, want) {
			t.Fatalf("run %d read back different data", run)
		}
	}
}

// Keys are written in ascending order: strings and numbers by value, struct keys field by field.
func TestSortMapKeys_AscendingKeys(t *testing.T) {

	type stringKeys struct{ M map[string]int }
	type structKeys struct{ M map[ionKey]int }

	SortMapKeys(&stringKeys{})
	SortMapKeys(&structKeys{})

	b, e := msgpack.Marshal(&stringKeys{map[string]int{"b": 2, "c": 3, "a": 1, "B": 0}})
	if e != nil {
		t.Fatal(e)
	}
	if got, want := mapKeys[string](t, b), []string{"B", "a", "b", "c"}; !slices.Equal(got, want) {
		t.Errorf("string keys written as %v, want %v", got, want)
	}

	b, e = msgpack.Marshal(&structKeys{map[ionKey]int{
		{"PEPK", 1000.5, 3}: 0,
		{"PEPK", 1000.5, 2}: 0,
		{"PEPK", 984.5, 2}:  0,
		{"AAK", 1200.1, 1}:  0,
	}})
	if e != nil {
		t.Fatal(e)
	}
	want := []ionKey{{"AAK", 1200.1, 1}, {"PEPK", 984.5, 2}, {"PEPK", 1000.5, 2}, {"PEPK", 1000.5, 3}}
	if got := mapKeys[ionKey](t, b); !slices.Equal(got, want) {
		t.Errorf("struct keys written as %v, want %v", got, want)
	}
}

// mapKeys reads the keys of the map in the only field of a struct that msgpack wrote as a map
func mapKeys[K any](t *testing.T, b []byte) []K {
	t.Helper()
	dec := msgpack.NewDecoder(bytes.NewReader(b))
	if n, e := dec.DecodeMapLen(); e != nil || n != 1 {
		t.Fatalf("struct header: %d fields, %v", n, e)
	}
	if _, e := dec.DecodeString(); e != nil {
		t.Fatal(e)
	}
	n, e := dec.DecodeMapLen()
	if e != nil {
		t.Fatal(e)
	}
	keys := make([]K, n)
	for i := range keys {
		if e := dec.Decode(&keys[i]); e != nil {
			t.Fatal(e)
		}
		if e := dec.Skip(); e != nil {
			t.Fatal(e)
		}
	}
	return keys
}

func TestCompareKeys(t *testing.T) {

	a, b := 1, 2
	tests := []struct {
		name string
		x, y any
		want int
	}{
		{"string", "a", "b", -1},
		{"int", -1, 1, -1},
		{"uint", uint8(2), uint8(1), 1},
		{"float", 1.5, 1.5, 0},
		{"bool", false, true, -1},
		{"struct", ionKey{"A", 2, 1}, ionKey{"A", 1, 9}, 1},
		{"array", [2]int{1, 2}, [2]int{1, 3}, -1},
		{"nil pointer first", (*int)(nil), &a, -1},
		{"pointer", &b, &a, 1},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			if got := compareKeys(reflect.ValueOf(tt.x), reflect.ValueOf(tt.y)); got != tt.want {
				t.Errorf("compareKeys(%v, %v) = %d, want %d", tt.x, tt.y, got, tt.want)
			}
		})
	}
}
