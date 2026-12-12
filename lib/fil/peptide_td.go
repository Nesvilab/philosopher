package fil

import (
	"errors"
	"os"

	"github.com/Nesvilab/philosopher/lib/cla"
	"github.com/Nesvilab/philosopher/lib/id"
	"github.com/Nesvilab/philosopher/lib/uti"

	"github.com/parquet-go/parquet-go"
)

// PeptideTargetDecoyFile is the file filter writes to the workspace with every peptide of the
// search, one per stripped sequence, so that IonQuant can compute a peptide FDR across
// experiments
const PeptideTargetDecoyFile = "peptide_target_decoy.parquet"

// peptideTargetDecoyRow is one row of PeptideTargetDecoyFile. The field order is the column order
type peptideTargetDecoyRow struct {
	Peptide     string  `parquet:"peptide"`
	Probability float64 `parquet:"probability"`
	IsDecoy     bool    `parquet:"is_decoy"`
}

// writePeptideTargetDecoy writes one row per peptide of peptides, the groups GetUniquePeptides
// gives, to path. A row holds the Probability and the decoy status of the best PSM of the
// stripped sequence, the first one of its group. Without group FDR these are the PSMs the
// peptide FDR scores the peptides on, so the rows are the targets and decoys PepXMLFDRFilter
// counts at the peptide level; with group FDR that FDR counts a sequence once in each group,
// and the rows stay one per sequence. The rows are sorted by peptide. It returns the numbers of
// target and decoy rows
func writePeptideTargetDecoy(peptides map[string]id.PepIDListPtrs, decoyTag, path string) (targets, decoys int, err error) {

	rows := make([]peptideTargetDecoyRow, 0, len(peptides))
	for _, k := range uti.SortedKeys(peptides) {
		group := peptides[k]
		if len(group) == 0 {
			continue
		}
		psm := group[0]
		isDecoy := cla.IsDecoyPSM(*psm, decoyTag)
		if isDecoy {
			decoys++
		} else {
			targets++
		}
		rows = append(rows, peptideTargetDecoyRow{Peptide: k, Probability: psm.Probability, IsDecoy: isDecoy})
	}

	file, err := os.Create(path)
	if err != nil {
		return 0, 0, err
	}

	err = parquet.Write(file, rows, parquet.Compression(&parquet.Snappy))
	if e := file.Close(); err == nil {
		err = e
	}
	if err != nil {
		// do not leave a partial file that a later step could read
		return 0, 0, errors.Join(err, os.Remove(path))
	}

	return targets, decoys, nil
}
