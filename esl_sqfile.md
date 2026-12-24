# esl_sqfile - unaligned sequence file input/output

The `sqfile` module handles unaligned sequence input from data files,
such as FASTA files.

`sqfile` can automatically recognize and parse several different
file formats, including FASTA, UniProt, Genbank, DDBJ, and EMBL.
Additionally, it can read individual unaligned sequences from multiple
alignment files in several different formats, including Stockholm,
Clustal, aligned FASTA, A3M, PSI-BLAST, and Phylip.

Compared to other fast FASTA parsers including Heng Li's kseq,
Helicase, Needletail, Paraseq, and RabbitFX, esl_sqfile's parser is
slower (currently about 1.4x slower than kseq), but is more robust to
allowing common variations and catching errors in FASTA files. For
example, esl_sqfile rejects invalid characters, skips spaces and tabs
in sequence lines, and accepts both lower and upper case residues.

Sequences can be read from normal files, directly from a `stdin` pipe,
or from `gzip`-compressed files.

Sequence files can be automatically looked for in a list of one or
more database directories, specified by an environment variable (such
as `UNIPROTDB`).

The module uses an `ESL_SQFILE` object, which maintains state
information for an open sequence file while it's being read.


## examples

### reading sequences from a file

The `eslSQFILE_EXAMPLE` example at the end of `esl_sqfile.c` 
opens a file, reads sequences from it one at a time, then
closes the file.

A FASTA file named `seqfile` is opened for reading by calling
`esl_sqfile_Open(filename, format, env, &sqfp)`, which creates a new
`ESL_SQFILE` and returns it through the `sqfp` pointer. If the
`format` is passed as `eslSQFILE_UNKNOWN`, then the format of the file
is autodetected. Here, we bypass autodetection by asserting that the
file is in FASTA format by passing a `eslSQFILE_FASTA` code.  The
optional `env` argument is described below too; here, we're passing
`NULL` and not using it.

Several things can go wrong in trying to open a sequence file that are
beyond the control of Easel or your application, so it's important
that you check the return code. `esl_sqfile_Open()` returns
`eslENOTFOUND` if the file can't be opened, and `eslEFORMAT` if the
file is empty or if autodetection can't determine its format.

Additionally, internal errors might be thrown, which you should check
for if you installed a nonfatal error handler.

The file is then read one sequence at a time by calling
`esl_sq_Read(sqfp, sq)`. This function returns `eslOK`
if it read a new sequence, and leaves that sequence in the `sq`
object that the caller provided. When there is no more data in the
file, `esl_sq_Read()` returns `eslEOF`.

If at any point the file does not appear to be in the proper format,
`esl_sq_Read()` returns `eslEFORMAT`. The application
must check for this. The API can provide a little information about
what went wrong and where. `sqfp->filename` is the name of the
file that we were parsing (not necessarily the same as
`seqfile`; `sqfp->filename` can be a full pathname if we
used an `env` argument to look for `seqfile` in installed
database directories). The function `esl_sqfile_GetErrorBuf()`
should be called to get a pointer to the generated error message. The
buffer is a brief explanatory message that gets filled in when a
`eslEFORMAT` error occurs.

Unlike in the MSA module, you don't get access to the current line
text; some of sqfile's parsers use fast block-based (`fread()`) input
instead of line-based input.

We can reuse the same `ESL_SQ` object for subsequent sequences
by calling `esl_sq_Reuse()` on it when we're done with the
previous sequence. If we wanted to load a set of sequences, we'd
`_Create()` an array of `ESL_SQ` objects.

Finally, to clean up properly, a `ESL_SQ` that was created is
destroyed with `esl_sq_Destroy(sq)`, and a `ESL_SQFILE`
is closed with `esl_sqfile_Close()`.

## digital sequence input mode

Most Easel-based programs manipulate sequences in Easel's digital
sequence format, using `alphabet`, as opposed to manipulating
them as plaintext. The `sqfile` reader can be used either in text
mode or digital mode. In text mode, you get the `sq->seq` field
of the `ESL_SQ`; in digital mode, you get `sq->dsq`.

To use digital mode, both the `ESL_SQFILE` reader and the
`ESL_SQ` sequence object must be set to digital mode. The
reader, because it has an input map that maps plaintext input
characters to internal residue codes (plaintext or digital), or
errors. The sequence object, because it needs to have either its
`seq` or `dsq` field allocated. Both also carry a copy of
the pointer to the alphabet.

The `eslSQFILE_EXAMPLE2` example in `esl_sqfile.c` shows the standard
idiom for opening files in digital mode, autoguessing their format and
alphabet by default, and allowing format and alphabet to be specified
on the command line.


## accepted formats

Accepted unaligned sequence file formats (and their Easel format
codes) include:

| name    | code                | description                     |
|---------|---------------------|---------------------------------|
| fasta   | `eslSQFILE_FASTA`   | FASTA format                    |
| embl    | `eslSQFILE_EMBL`    | EMBL DNA database format        |
| genbank | `eslSQFILE_GENBANK` | GenBank DNA database format     |
| ddbj    | `eslSQFILE_DDBJ`    | DDBJ DNA database format        |
| uniprot | `eslSQFILE_UNIPROT` | UniProtKB .dat flatfile format  |

The above names, case-insensitive, are what a user uses to specify a
format on a command line: i.e. `--informat fasta` or
`--informat FASTA`.

The codes are what you use as a developer to specify a format to an
Easel function call.

Additionally, there is a code `eslSQFILE_UNKNOWN`. It
tells `esl_sqfile_Open()` to perform format
autodetection.

## UniProtKB names and descriptions

UniProtKB .dat flatfiles are a specific EMBL flatfile format. The
Easel `uniprot` format parser is specialized to construct sequence
names and descriptions exactly as UniProtKB itself does when they
convert flatfiles to FASTA format. One reason we do this is so that
`easel reformat fasta` of a .dat file reproduces UniProtKB's own FASTA
file. For example:

```
>sp|P16650|TGB1_PVSP Movement and silencing protein TGBp1 OS=Potato virus S (strain Peruvian) OX=12170 GN=ORF2 PE=3 SV=1
```

The name `sq->name` is constructed as `<db>|<acc>|<id>`. The accession
field `sq->acc` is left empty. The description `sq->desc` is
constructed exactly as the UniProtKB FASTA files are formatted,
including species, taxonomy identifier, optional gene name, protein
evidence code, and sequence variant number.

`easel sindex` indexes this constructed name as its primary key.  This
might be surprising behavior, given that this is not the actual `ID`
of the sequence record. However, it also indexes `<acc>` and `<id>` as
secondary keys for UniProt files, as its `-u` option does for UniProt
FASTA files, so sequences can still be retrieved from UniProtKB flat
files by their id or accession. Moreover, sequences identified in
UniProtKB FASTA files can be retrieved from flat files without having
to parse id or accession out of the `sp|P16650|TGB1_PVSP` name.

If you don't want this specialized behavior, use `--informat embl`.
The EMBL parser parses the common denominator of ENA DNA sequence and
UniProtKB protein sequence files. It leaves the `ID`, `AC`, and `DE`
information as it appears in the file.

Autodetection detects UniProtKB files using the ID line: UniProtKB
protein sequence database ID lines end in a sequence length in `AA.`,
ENA DNA sequence database ID lines end in `BP.`.

## reading from stdin and compressed files

There are two special cases for input files.

The module can read sequence input from a stdin pipe. If the
`seqfile` argument is "-", `esl_sqfile_Open()` "opens"
standard input (really, it just associates `stdin`, which is
always open, with the `ESL_SQFILE`).

The module can read compressed sequence files. If the `seqfile`
argument to `esl_sqfile_Open()` ends in `.gz`, the file
is assumed to be compressed with `gzip`; instead of opening it
normally, `esl_sqfile_Open()` opens it as a pipe from
`gzip -dc`. Your system must support pipes to use
this. 

Obviously, the user must also have `gzip` installed and in the PATH.
Also, the OS must support the `popen()` system call (POSIX.2 compliant
operating systems do). The `configure` script automatically checks
this at compile-time and defines `HAVE_POPEN` appropriately.


