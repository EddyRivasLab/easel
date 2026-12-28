# esl_sqfile - unaligned sequence file input/output

The `sqfile` module handles unaligned sequence input from different
sources (files, streams, memory) and in various formats (FASTA,
UniProt, GenBank).

In addition to unaligned sequence input formats, `sqfile` can read
individual unaligned sequences sequentially from multiple sequence
alignment files.

Compared to other fast FASTA parsers including Heng Li's kseq,
Helicase, Needletail, Paraseq, and RabbitFX, esl_sqfile's parser is
slower (currently about 1.4x slower than kseq), but is more robust to
common variations and errors in user-provided files. For example,
esl_sqfile rejects invalid characters, skips spaces and tabs in
sequence lines, and accepts both lower and upper case residues.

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


## reading in chunks, for parallel parsing

`sqfile` has a retrofitted system for fast parallel sequence input,
referred to as "chunking". Because this system was added on top of a
lot of preexisting old code, the implementation is convoluted. Both
`sq` and `sqfile` should be refactored from a clean slate at some
point.  They've accumulated substantial technical debt.

Parsing sequence records is cpu-intensive and expensive. Raw `fread()`
delivers data much faster than that data can be parsed. In a
multithreaded parallel program, it's advantageous to split reading and
parsing: chunks of records are read serially at close to fread()
speed, then parsed in parallel by workers. In a serial program, the
same abstraction still works; it just has one reader and one parser.

A "chunk" is a set of complete records. It's at least `nbytes` long, and
ends at the first record start at or after its `nbytes`'th byte (or at
the end of the input). A record start is a line that begins with the
format's record prefix: `>` for FASTA, `ID   ` for UniProt and EMBL,
`LOCUS   ` for GenBank and DDBJ. 

Since chunks are always cut where the serial parser would start a new
record anyway, parsing chunks separately gives the same records, with
the same record offsets, as reading the input with
`esl_sqfile_Read()`. A chunk size of about 1 MB is a reasonable
default. 

If a single record is bigger than `nbytes` (a chromosome, say), we
grow the input buffer to accommodate it. This means that chunked input
isn't currently designed for very long DNA sequences;
`esl_sqfile_ReadWindow()` still uses an older, non-parallel strategy.
In a future refactoring, I plan to add support for "continuation"
chunks, allowing a chunk to be a prefix of a single continuing record,
not just 1+ complete records. 

In the existing `sqfile` implementation, `ESL_SQFILE` is both a reader
and a parser. The chunking implementation works on top of this by
having an `ESL_SQFILE` in the reader and a specialized second kind of
`ESL_SQFILE` in the workers that's called a "chunk parser".  The
program creates one chunk parser per worker, typically before starting
the worker threads, with `esl_sqfile_CreateChunkParser(sqfp,
&chunkfp)`.  The chunk parser copies the reader's format and input
map, so the chunk parsers must be created only after the reader
`ESL_SQFILE` has been fully configured, and all these `ESL_SQFILE`'s
(reader and parsers) share a pointer to a single alphabet.  The chunk
parser takes advantage of the fact that the legacy implementation
already supported parsing records out of memory buffers.

A worker calls `esl_sqfile_ReadChunk(sqfp, nbytes, chu)` to read the
next chunk of raw, unparsed input from the open `ESL_SQFILE` reader
into an `ESL_SQFILE_CHUNK`. The worker then hands the chunk to its
parser with `esl_sqfile_SetChunk(chunkfp, chu)`. Subsequent
`esl_sqfile_Read(chunkfp, sq)` calls return individual `ESL_SQ`
records until `eslEOF`.

In a threaded program, each worker thread owns one chunk, one chunk
parser, and one `ESL_SQ`. The workers share the one open reader
`sqfp`.  Access to the reader `sqfp` is controlled by a shared mutex;
`esl_sqfile_ReadChunk(sqfp, nbytes, chu)` is serialized via this mutex
so only one worker can be calling it at any given time. Thread safety
is guaranteed by ownership, with the exception of the shared reader
`ESL_SQFILE`; any call on the reader `ESL_SQFILE` while workers may be
running, such as `esl_sqfile_Position()`, must hold the mutex.

(I explored an alternative strategy where the reader maintains a queue
of chunks that it pre-fills, handing full chunks to workers. This
strategy makes input read-ahead explicit; workers get a prefilled
chunk, rather than providing an empty one to the reader and waiting
for it to be filled. Because the operating system does its own
read-ahead on sequential inputs, this more complex strategy doesn't
appear to be needed.)

`esl_sqfile_IsChunkable(sqfp)` says whether chunked
input can be used. All unaligned formats (except our legacy internal
daemon format) support it. MSA inputs need to go through the original
serial `esl_sqfile_Read()` path.

Chunked input works on streams (stdin, pipes, `.gz` files) as well as
files, because `esl_sqfile_ReadChunk()` only reads forward.
`esl_sqfile_ReadChunk()`, `esl_sqfile_Read()`, and
`esl_sqfile_Position()` calls on `sqfp` can be mixed: for example, a
program can rewind a seekable input file with
`esl_sqfile_Position(sqfp, 0)` and read the input in chunks again.

The chunk parser borrows the chunk's memory, so the program must not
reuse or free an `ESL_SQFILE_CHUNK` while its chunk parser is still
parsing it. Call `esl_sqfile_SetChunk()` again for each new chunk; a
chunk parser has no other state that carries over between chunks.

### handling parse errors in chunks

If there is a parse error in the input, we want to report the earliest
one, just as a serial `esl_sqfile_Read()` loop would do; but even
though the reader reads chunks in sequential order, workers may finish
them out of order. This requires the program to use a little extra
machinery for parse error handling. When any worker encounters any
parse error, the program must stop issuing new chunks to workers,
allow all workers to finish the chunks they are working on, and then
if more than one chunk has a parse error, report the one for the chunk
with the smallest offset.

It is useful to report the line number on which the parse error
occurred, so the user can see where the problem is. However, it is
somewhat expensive to have the reader count newlines, so newline
counting is in the parser; but since chunks are processed
independently in parallel, absolute line numbers are only known for
the first chunk.  On subsequent chunks, the chunked strategy only
knows the byte offset where the parser detected the error.  An
`esl_sqfile` parse error therefore ends with either " at line: <n>" or
" at byte offset: <n>" (a 0-based offset in the input). Chances are
that if a file has a formatting issue, that issue will appear early in
the file, so line numbers will usually be reported; only an issue deep
in the file will have to be reported as a bare byte offset.

