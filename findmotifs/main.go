package main

import (
	"bufio"
	"flag"
	"fmt"
	"os"
	"strings"
)

var infasta string
var singularMotif string
var motiffile string
var matchfile string
var nummatchfile string

func init() {
	flag.StringVar(&infasta, "fi", "none", "Filename for the FASTA file containing sequences to search for motifs.")
	flag.StringVar(&singularMotif, "motif", "none", "IUPAC notation for a singular motif to be found. Must be specified if no motif file is specified.")
	flag.StringVar(&motiffile, "mf", "none", "Text file containing motifs in IUPAC notation, one motif per line. Must be specified if no singular motif is given on the command line.")
	flag.StringVar(&matchfile, "matches", "matches.csv", "Base filename for the CSV file containing results.")
	flag.StringVar(&nummatchfile, "nm", "num_matches.csv", "Base filename for the CSV file containing the number of matches for each sequence.")
}

func main() {
	flag.Parse()
	if singularMotif == "none" && motiffile == "none" {
		flag.Usage()
		os.Exit(1)
	}
	fmt.Println("Finding motif position in sequences")

	motifs := make([]string, 1)
	if singularMotif != "none" {
		motifs[0] = strings.ToUpper(singularMotif)
	} else { //due to the usage statement we added earlier, this means we have a file of motifs
		motifs = ReadMotifsFromFile(motiffile)
	}

	f := ReadFasta(infasta)
	keys := GetKeys(f)

	for i := range motifs {
		currentMotif := motifs[i]
		revComp := ReverseComplement(currentMotif)

		fmt.Println("-------------------------------------")
		fmt.Println("Currently analyzing motif", currentMotif, "and reverse complement", revComp)

		file, err := os.Create(currentMotif + "_" + matchfile) // truncates once, at the start of the run
		if err != nil {
			panic(err)
		}
		defer file.Close()

		w := bufio.NewWriter(file)
		defer w.Flush() // deferred last-in-first-out, so this runs before file.Close()

		fmt.Fprintln(w, "name,start,end,center,seqCenter")

		file2, err2 := os.Create(currentMotif + "_" + nummatchfile) // truncates once, at the start of the run
		if err2 != nil {
			panic(err2)
		}
		defer file.Close()

		mw := bufio.NewWriter(file2)
		defer mw.Flush() // deferred last-in-first-out, so this runs before file.Close()

		fmt.Fprintln(mw, "name,numMatches")

		for k := range keys {
			motif_pos := FindMotifPosOneSequence(currentMotif, strings.ToUpper(f[keys[k]]))
			for j := range motif_pos {
				c1 := (motif_pos[j][1]-motif_pos[j][0])/2 + motif_pos[j][0]
				c2 := len(f[keys[k]]) / 2
				WriteMatch(w, keys[k], motif_pos[j][0], motif_pos[j][1], c1, c2)
			}
			WriteMatchNumber(mw, keys[k], len(motif_pos))
		}
	}
}
