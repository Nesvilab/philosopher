package uti_test

import (
	"slices"
	"testing"

	"github.com/Nesvilab/philosopher/lib/uti"
)

func TestSortedKeys(t *testing.T) {

	words := map[string]int{"PEPTIDEK": 1, "AAK": 2, "MK": 3, "": 4}
	if got, want := uti.SortedKeys(words), []string{"", "AAK", "MK", "PEPTIDEK"}; !slices.Equal(got, want) {
		t.Errorf("SortedKeys(%v) = %v, want %v", words, got, want)
	}

	// numeric keys sort as numbers, so charge 10 comes after charge 2
	charges := map[uint8]uint8{10: 0, 2: 0, 3: 0}
	if got, want := uti.SortedKeys(charges), []uint8{2, 3, 10}; !slices.Equal(got, want) {
		t.Errorf("SortedKeys(%v) = %v, want %v", charges, got, want)
	}

	if got := uti.SortedKeys(map[float64]float64{}); len(got) != 0 {
		t.Errorf("SortedKeys of an empty map = %v, want no keys", got)
	}
}
