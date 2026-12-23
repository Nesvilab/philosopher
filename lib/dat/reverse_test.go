package dat

import "testing"

// A decoy is the target reversed, with a leading M kept in place.
func TestReverseSeq(t *testing.T) {
	tests := []struct{ name, seq, want string }{
		{"empty", "", ""},
		{"one residue", "A", "A"},
		{"M alone", "M", "M"},
		{"no M, even length", "ABCD", "DCBA"},
		{"no M, odd length", "ABCDE", "EDCBA"},
		{"M, even length", "MABCDE", "MEDCBA"},
		{"M, odd length", "MABCD", "MDCBA"},
		{"M, length 3", "MAB", "MBA"},
		{"M, length 2", "MA", "MA"},
		{"M, odd length protein", "MTARGETSEQR", "MRQESTEGRAT"},
		{"lowercase m is reversed", "mABCD", "DCBAm"},
		{"multi-byte runes", "MAéBC", "MCBéA"},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			if got := reverseSeq(tt.seq); got != tt.want {
				t.Errorf("reverseSeq(%q) = %q, want %q", tt.seq, got, tt.want)
			}
		})
	}
}
