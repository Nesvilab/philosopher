package fil

import (
	"fmt"
	"os"
	"path/filepath"
	"testing"

	"github.com/Nesvilab/philosopher/lib/id"
)

// modsPepXML is a pepXML holding one PSM of the peptide AASCAK, with the modifications its header
// declares and the ones the PSM carries to be filled in. The masses in the tests below are written
// as MSFragger writes them.
const modsPepXML = `<?xml version="1.0" encoding="UTF-8"?>
<msms_pipeline_analysis date="2026-12-15T00:00:00" xmlns="http://regis-web.systemsbiology.net/pepXML" summary_xml="t.pepXML">
<analysis_summary analysis="peptideprophet" time="2026-12-15T00:00:00"><peptideprophet_summary version="t"><inputfile name="t.pepXML"/></peptideprophet_summary></analysis_summary>
<msms_run_summary base_name="t" raw_data_type="mzML" raw_data="mzML">
<search_summary base_name="t" search_engine="X! Tandem" search_engine_version="MSFragger-4.5" precursor_mass_type="monoisotopic" fragment_mass_type="monoisotopic" search_id="1">
<search_database local_path="t.fas" type="AA"/>
%s
</search_summary>
<spectrum_query start_scan="1" uncalibrated_precursor_neutral_mass="1000.0" assumed_charge="2" spectrum="t.1.1.2" end_scan="1" index="1" precursor_neutral_mass="1000.0" retention_time_sec="1.0">
<search_result><search_hit peptide="AASCAK" massdiff="0.0001" calc_neutral_pep_mass="1000.0" peptide_next_aa="A" num_missed_cleavages="0" num_tol_term="2" protein="P1" peptide_prev_aa="K" hit_rank="1">
%s
</search_hit></search_result></spectrum_query>
</msms_run_summary></msms_pipeline_analysis>
`

// Every modification --mods names is common and every other one is rare, read out of a pepXML as
// filter reads it: the mass of a modification there is not always the one --mods states.
func TestAssignGroupsModsOfPepXML(t *testing.T) {

	const (
		// TMTpro on the peptide N-terminus, whose fifth decimal rounds up
		tmtProNTerm = `<terminal_modification terminus="N" protein_terminus="N" massdiff="304.20715" mass="305.21497" variable="Y"/>`
		tmtProHit   = `<modification_info mod_nterm_mass="305.21497" modified_peptide="x"></modification_info>`

		// acetyl on a lysine with a fixed TMT label, declared with the whole mass of the site
		fixedK   = `<aminoacid_modification aminoacid="K" massdiff="229.16293" mass="357.25790" variable="N"/>`
		acetylK  = `<aminoacid_modification aminoacid="K" massdiff="271.17349" mass="399.26846" variable="Y"/>`
		acetylKT = `<modification_info modified_peptide="x"><mod_aminoacid_mass position="6" mass="399.26846"/></modification_info>`

		// the same acetyl declared with its own mass, as MSFragger did before 4.5
		acetylKOld = `<aminoacid_modification aminoacid="K" massdiff="42.01056" mass="399.26846" variable="Y"/>`

		// fixed modifications on both N-termini: the protein one is declared with the peptide one
		fixedN     = `<terminal_modification terminus="N" protein_terminus="N" massdiff="229.16293" mass="230.17075" variable="N"/>`
		fixedProtN = `<terminal_modification terminus="N" protein_terminus="Y" massdiff="243.17858" mass="244.18640" variable="N"/>`
		acetylN    = `<terminal_modification terminus="N" protein_terminus="N" massdiff="271.17349" mass="272.18131" variable="Y"/>`
		acetylPN   = `<terminal_modification terminus="N" protein_terminus="Y" massdiff="285.18914" mass="286.19696" variable="Y"/>`
		nTermHit   = `<modification_info mod_nterm_mass="272.18131" modified_peptide="x"></modification_info>`
		protNHit   = `<modification_info mod_nterm_mass="286.19696" modified_peptide="x"></modification_info>`

		// a fixed modification of the C-terminus, whose mass includes a hydroxyl and a proton
		fixedC   = `<terminal_modification terminus="C" protein_terminus="N" massdiff="10.0" mass="28.010016" variable="N"/>`
		amideC   = `<terminal_modification terminus="C" protein_terminus="N" massdiff="9.015984" mass="27.026" variable="Y"/>`
		cTermHit = `<modification_info mod_cterm_mass="27.026" modified_peptide="x"></modification_info>`

		phosphoS  = `<aminoacid_modification aminoacid="S" massdiff="79.96633" mass="166.99836" variable="Y"/>`
		sulfoS    = `<aminoacid_modification aminoacid="S" massdiff="79.95682" mass="166.98885" variable="Y"/>`
		sulfoSHit = `<modification_info modified_peptide="x"><mod_aminoacid_mass position="3" mass="166.98885"/></modification_info>`

		onlyFixed = `<modification_info mod_nterm_mass="230.17075" modified_peptide="x"><mod_aminoacid_mass position="6" mass="357.25790"/></modification_info>`
	)

	tests := []struct {
		name   string
		header string
		hit    string
		mods   string
		want   string
	}{
		{name: "rounded up in --mods", header: tmtProNTerm, hit: tmtProHit, mods: "M:15.9949,n:304.2072", want: modsCommon},
		{name: "cut in --mods", header: tmtProNTerm, hit: tmtProHit, mods: "M:15.9949,n:304.2071", want: modsCommon},
		{name: "five decimals in --mods", header: tmtProNTerm, hit: tmtProHit, mods: "n:304.20715", want: modsCommon},
		{name: "not in --mods", header: tmtProNTerm, hit: tmtProHit, mods: "M:15.9949,n:42.0106", want: modsRare},
		{name: "in --mods on another site", header: tmtProNTerm, hit: tmtProHit, mods: "K:304.2072,N:304.2072", want: modsRare},
		{name: "nothing in --mods", header: tmtProNTerm, hit: tmtProHit, mods: "", want: modsRare},

		{name: "variable mass on a residue with a fixed one", header: fixedK + acetylK, hit: acetylKT, mods: "K:42.0106", want: modsCommon},
		{name: "whole mass on a residue with a fixed one", header: fixedK + acetylK, hit: acetylKT, mods: "K:271.1735", want: modsCommon},
		{name: "declared without the fixed mass", header: fixedK + acetylKOld, hit: acetylKT, mods: "K:42.0106", want: modsCommon},
		{name: "another one on a residue with a fixed one", header: fixedK + acetylK, hit: acetylKT, mods: "K:114.0429", want: modsRare},
		{name: "the fixed mass itself names nothing else", header: fixedK + acetylK, hit: acetylKT, mods: "K:229.1629", want: modsRare},
		{name: "the fixed mass of another residue", header: fixedK + phosphoS + sulfoS, hit: sulfoSHit, mods: "S:-149.2061", want: modsRare},
		{name: "only fixed ones", header: fixedN + fixedK, hit: onlyFixed, mods: "K:42.0106", want: modsUnmodified},

		{name: "a terminus with a fixed one", header: fixedN + acetylN, hit: nTermHit, mods: "n:42.0106", want: modsCommon},
		{name: "another one on a terminus with a fixed one", header: fixedN + acetylN, hit: nTermHit, mods: "n:43.0058", want: modsRare},
		{name: "a protein terminus with two fixed ones", header: fixedN + fixedProtN + acetylN + acetylPN, hit: protNHit, mods: "n:42.0106", want: modsCommon},
		{name: "a C-terminus with a fixed one", header: fixedC + amideC, hit: cTermHit, mods: "c:-0.9840", want: modsCommon},

		// 0.0095 Da apart, the closest two modifications of one residue
		{name: "sulfo is not phospho", header: phosphoS + sulfoS, hit: sulfoSHit, mods: "S:79.9663", want: modsRare},
		{name: "sulfo", header: phosphoS + sulfoS, hit: sulfoSHit, mods: "S:79.9568", want: modsCommon},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {

			f := filepath.Join(t.TempDir(), "t.pepXML")
			if err := os.WriteFile(f, []byte(fmt.Sprintf(modsPepXML, tt.header, tt.hit)), 0o644); err != nil {
				t.Fatal(err)
			}

			psms, _, declared := id.ReadPepXMLInput(f, "rev_", t.TempDir(), false)
			if len(psms) != 1 {
				t.Fatalf("read %d PSMs, want 1", len(psms))
			}

			AssignGroups(psms, []string{GroupMods}, tt.mods, declared)

			if want := "Mods=" + tt.want; psms[0].Class != want {
				t.Errorf("--mods %q: group = %q, want %q, modifications %+v", tt.mods, psms[0].Class, want, psms[0].Modifications.IndexSlice)
			}
		})
	}
}
