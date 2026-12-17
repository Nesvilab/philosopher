package mzn

import "testing"

// the cases of batmass-io's ScanIdNumTest.getNumFromId, then the choices of this port
func TestScanIdNum(t *testing.T) {

	tests := []struct {
		id       string
		fallback int
		want     int
	}{
		{"controllerType=0 controllerNumber=1 scan=2 demux=0", 23, 23},
		{"sample=2 period=3 cycle=4 experiment=5", 23, 23},
		{"frame=2 scan=3", 23, 23},
		{"controllerType=1 controllerNumber=1 scan=23", 3, 3},
		{"controllerType=0 controllerNumber=1 scan=23", 3, 23},
		{"function=0 process=1 scan=23", 2, 2},
		{"jobRun=0 spotLabel=asw spectrum=23", 3, 3},
		{"23", 2, 23},
		{"scan=23", 2, 23},
		{"spectrum=23", 2, 23},
		{"scanId=23", 3, 23},
		{"index=23", 2, 24},
		{"frame=2", 23, 2},

		// an empty ID takes the fallback, where batmass-io throws
		{"", 7, 7},
		{"  ", 7, 7},
		// the ID is trimmed
		{" controllerType=0 controllerNumber=1 scan=23\n", 3, 23},
		// each pattern matches the whole ID
		{"merged=23", 7, 7},
		{"scan=23 demux=1", 7, 7},
		{"controllerType=0 controllerNumber=1 scan=23 extra", 7, 7},
		// leading zeros are dropped, as Integer.parseInt drops them
		{"scan=0023", 7, 23},
		// index=N counts from 0, whatever the fallback
		{"index=0", 7, 1},
		{"index=0023", 7, 24},
	}

	for _, tt := range tests {
		if got := ScanIdNum(tt.id, tt.fallback); got != tt.want {
			t.Errorf("ScanIdNum(%q, %d) = %d, want %d", tt.id, tt.fallback, got, tt.want)
		}
	}
}

// the cases of batmass-io's ScanIdNumTest.isPattern1
func TestIsPattern1(t *testing.T) {

	tests := []struct {
		id   string
		want bool
	}{
		{"controllerType=0 controllerNumber=1 scan=2 demux=0", true},
		{"sample=2 period=3 cycle=4 experiment=5", true},
		{"frame=2 scan=3", true},
		{"controllerType=1 controllerNumber=1 scan=23", true},
		{"controllerType=0 controllerNumber=1 scan=23", false},
		{"function=0 process=1 scan=23", true},
		{"jobRun=0 spotLabel=asw spectrum=23", true},
		{"23", false},
		{"scan=23", false},
		{"spectrum=23", false},
		{"scanId=23", false},
		{"index=23", false},
		{"frame=2", false},
	}

	for _, tt := range tests {
		if got := isPattern1(tt.id); got != tt.want {
			t.Errorf("isPattern1(%q) = %t, want %t", tt.id, got, tt.want)
		}
	}
}
