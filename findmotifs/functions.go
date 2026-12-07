package main

import (
	"bufio"
	"fmt"
	"io"
	"os"
	"regexp"
	"strconv"
	"strings"
)

const maxCapacity = 8192 * 8192

/*
FindMotifPosOneSeq takes in a motif string and a reference string and finds all the positions for the motif
in the reference, returned as a 2D slice of ints, with each subslice being 2 long containing [start (inclusive), end (exclusive)].
In the context of this program, this means the reference is a chromosome string.
*/
func FindMotifPosOneSequence(motif string, chrom string) [][]int {
	motif_regex := ParseMotif(motif)
	re := regexp.MustCompile(motif_regex)
	motif_pos := re.FindAllStringIndex(chrom, -1)

	//find reverse complement of the motif
	motif_revcomp := ReverseComplement(motif)
	motif_revcomp_regex := ParseMotif(motif_revcomp)
	re2 := regexp.MustCompile(motif_revcomp_regex)
	motif_pos_revcomp := re2.FindAllStringIndex(chrom, -1)

	return append(motif_pos, motif_pos_revcomp...)
}

/*
ParseMotif is a function that takes a singular DNA sequence motif and returns a string
to be passed to FindMotifPosOneChrom, which gets parsed as a regular expression.
The difference here is that ParseMotif will specify A, T, C, G for corresponding DNA sequence letters,
such as W for A or T.
*/
func ParseMotif(motif string) string {
	parsedMotif := ""
	for i := 0; i < len(motif); i++ {
		c := motif[i]
		if c == 'A' {
			parsedMotif += "A"
		} else if c == 'T' {
			parsedMotif += "T"
		} else if c == 'G' {
			parsedMotif += "G"
		} else if c == 'C' {
			parsedMotif += "C"
		} else if c == 'W' { //weak: indicates A or T
			parsedMotif += "[AT]"
		} else if c == 'S' { //strong: indicates C or G
			parsedMotif += "[CG]"
		} else if c == 'M' { //amino: indicates A or C
			parsedMotif += "[AC]"
		} else if c == 'K' { //keto: indicates T or G
			parsedMotif += "[TG]"
		} else if c == 'R' { //purine: indicates A or G
			parsedMotif += "[AG]"
		} else if c == 'Y' { //pyrimidine: indicates C or T
			parsedMotif += "[CT]"
		} else if c == 'B' { //not A
			parsedMotif += "[GTC]"
		} else if c == 'D' { //not C
			parsedMotif += "[AGT]"
		} else if c == 'H' { //not G
			parsedMotif += "[ATC]"
		} else if c == 'V' { //not T
			parsedMotif += "[AGC]"
		} else if c == 'N' {
			parsedMotif += "[AGCT]"
		} else {
			panic("Motif contains a character not in DNA sequence notation.")
		}
	}

	return parsedMotif
}

/*
ReverseComplement takes in a motif with standard IUPAC character nomenclature and returns the reverse complement
of the motif. For example, ATGNATAWW becomes WWTATNCTA.
*/
func ReverseComplement(motif string) string {
	newMotif := ""
	basePos := len(motif) - 1

	for i := range motif {
		n := basePos - i
		if motif[n] == 'A' {
			newMotif += "T"
		} else if motif[n] == 'T' {
			newMotif += "A"
		} else if motif[n] == 'C' {
			newMotif += "G"
		} else if motif[n] == 'G' {
			newMotif += "C"
		} else if motif[n] == 'R' {
			newMotif += "Y"
		} else if motif[n] == 'Y' {
			newMotif += "R"
		} else if motif[n] == 'B' {
			newMotif += "V"
		} else if motif[n] == 'V' {
			newMotif += "B"
		} else if motif[n] == 'D' {
			newMotif += "H"
		} else if motif[n] == 'H' {
			newMotif += "D"
		} else { //in this case, we assume W, S, or N, which are unchanged. The parsing of the motif into the correct regex handles stray cases.
			newMotif += string(motif[n])
		}
	}

	return newMotif
}

/*
ReadFasta takes in a filename for a FASTA file and returns a fasta (a map from strings to strings)
taken from the file.
*/
func ReadFasta(filename string) map[string]string {
	f := make(map[string]string)

	file, err := os.Open(filename)
	if err != nil {
		panic(err)
	}
	defer file.Close()

	scanner := bufio.NewScanner(file)
	buf := make([]byte, maxCapacity)
	scanner.Buffer(buf, maxCapacity)

	var currentDesc string
	var seqBuilder strings.Builder
	haveRecord := false

	// saveRecord stores the record being built (if any) in the map.
	saveRecord := func() {
		if haveRecord {
			f[currentDesc] = seqBuilder.String()
		}
		seqBuilder.Reset()
	}

	for scanner.Scan() {
		line := strings.TrimSpace(scanner.Text())

		// skip blank lines
		if line == "" {
			continue
		}

		if strings.HasPrefix(line, ">") {
			// new record: save the previous one first
			saveRecord()
			currentDesc = line
			haveRecord = true
		} else {
			if !haveRecord {
				panic("Inputted FASTA file has sequence data before the first description line.")
			}
			seqBuilder.WriteString(line)
		}
	}

	if err := scanner.Err(); err != nil {
		panic(err)
	}

	// don't forget the final record
	saveRecord()

	return f
}

/*
ReadMotifsFromFile is a function that takes in a file of motifs, one motif per line.
It returns the capitalized motifs in a slice of strings. It also strips the lines and checks if the length is 0.
*/
func ReadMotifsFromFile(filename string) []string {
	motifs := make([]string, 0)
	//standard file reading code
	file, err := os.Open(filename)
	if err != nil {
		panic(err)
	}

	defer file.Close()

	scanner := bufio.NewScanner(file)
	for scanner.Scan() {
		currentLine := scanner.Text()
		currentMotif := strings.TrimSpace(currentLine)
		currentMotif = strings.ToUpper(currentMotif)
		motifs = append(motifs, currentMotif)
	}
	return motifs
}

/*
While you could use packages to do this, GetKeys allows us to use base Golang to get the keys for the FASTA map.
*/
func GetKeys(m map[string]string) []string {
	keys := make([]string, 0, len(m))
	for k := range m {
		keys = append(keys, k)
	}

	return keys
}

/*
WriteMatch writes a single row to a CSV file with columns: the name of the sequence, the start position of the motif found,
the end position of the motif found, the center of the motif, and the center of the sequence.
While the writing itself can be done with a single fmt.Fprintln statement, this function handles stray commas
and int to string conversion.
*/
func WriteMatch(w io.Writer, name string, start, end, c1, c2 int) {
	//handles name1 and name2 in case there are commas
	if strings.Contains(name, ",") {
		name = strings.ReplaceAll(name, ",", ";")
	}

	startString := strconv.Itoa(start)
	endString := strconv.Itoa(end)
	center1String := strconv.Itoa(c1)
	center2String := strconv.Itoa(c2)
	fmt.Fprintln(w, name+","+startString+","+endString+","+center1String+","+center2String)
}

/*
WriteMatchNumber writes a single row to a CSV file with columns: the name of the sequence, the number of times
the motif matched.
*/
func WriteMatchNumber(w io.Writer, name string, num int) {
	if strings.Contains(name, ",") {
		name = strings.ReplaceAll(name, ",", ";")
	}
	numString := strconv.Itoa(num)
	fmt.Fprintln(w, name+","+numString)
}
