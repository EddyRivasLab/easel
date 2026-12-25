# esl_buffer - reading input

The `buffer` module provides an abstract layer for building input
parsers. Different types of input -- including files, standard input,
piped output from executed commands, C strings, and raw memory -- can
be handled efficiently in a single API and a single object, an
`ESL_BUFFER`.

`ESL_BUFFER` enables multipass parsing of any input, even a
nonrewindable stream or pipe. A recurring problem in sequence file
parsing is that we need to know both the format (FASTA or Genbank, for
instance) and the alphabet (protein or nucleic acid, for instance) in
order to parse Easel-digitized sequence data records. To write "smart"
parsers that automagically determine the file format and alphabet, so
programs work transparently on lots of different file types without
users needing to specify them, we need three-pass parsing: one pass to
read raw data and determine the format, a second pass to parse the
format for sequence data and determine its alphabet, and finally the
actual parsing of digitized sequences. Multiple pass parsing of a
nonrewindable stream, such as standard input or the output of a
`gunzip` call, isn't possible without extra support. The `buffer`
module standardizes that support for all Easel input.

## examples

The `eslBUFFER_EXAMPLE` example at the end of `esl_buffer.c` 
reads a file line by line, with `esl_buffer_GetLine()`.

`esl_buffer_Open()` implements a standard Easel idiom for finding
input sources. If the `filename` argument is a single dash '-', it
will read from `stdin`. If the `filename` argument ends in `.gz`, it
will assume the file is a `gzip`-compressed input, and it will
decompress it on the fly with `gzip -dc` before reading it. If it does
not find the `filename` relative to the current directory, and if the
second argument (here `"TESTDIR"`) is non-`NULL`, it looks at the
setting of an environment variable `envvar`, which should contain a
colon-delimited list of directories to search to try to find
`filename`. Therefore all of the following commands will work and give
the same result:

```
  % ./esl_buffer_example foo.txt
```

```
  % cat foo.txt | ./esl_buffer_example -
```

```
  % gzip foo.txt
  % ./esl_buffer_example foo.txt.gz
```

```
  % mv foo.txt ${HOME}/mydir2/
  % export TESTDIR=${HOME}/mydir1:${HOME}/mydir2
  % ./esl_buffer_example foo.txt
```

This idiomatic flexibility comes in handy when using biological data.
Data are often kept in standard directories on systems (for example,
we maintain a symlink `/n/eddy_lab/data/Uniprot` on ours), so
having applications look for directory path listings in standardized
environment variables can help users save a lot of typing of long
paths. Data files can be big, so it's convenient to be able to
compress them and not have to decompress them to use them. It's
convenient to have applications support the power of using UNIX
command invocations in pipes, chaining the output of one command into
the input of another, so it's nice to automatically have any
Easel-based application read from standard input.

A couple of other things to notice about this example:

1. If the `esl_buffer_Open()` fails, it still returns a valid
   `ESL_BUFFER` structure, which contains nothing except a
   user-directed error message `bf->errmsg`. If you were going to
   continue past this error, you'd still want to `esl_buffer_Close()`
   the buffer.

2. `esl_buffer_GetLine()` returns a pointer to the start of the next
   line `p`, and its length in chars `n` (exclusive of any newline
   character). It does _not_ return a string - `p[n]` is _not_ a `NUL`
   byte `\0`. Standard C string functions, which expect
   `NUL`-terminated strings, can't be used on `p`. The reason is
   efficiency: the `ESL_BUFFER` is potentially looking at a read-only
   exact image of the input, and `esl_buffer_GetLine()` is not wasting
   any time making a copy of it. If you need a string, with an
   appended `\0` in the right place, see
   `esl_buffer_FetchLineAsStr()`.

### reading tokens

Because `ESL_BUFFER` prefers to give you pointers into a read-only
image of the input, the standard C `strtok()` function can't be used
to define tokens (whitespace-delimited fields, for example), because
`strtok()` tries to write a `\0` byte after each token it
defines. Therefore `ESL_BUFFER` provides its own token parsing
mechanism. Depending on whether or not you include newline characters
(`\r\n`) in the list of separator (delimiter) characters, it either
ignores newlines altogether, or it detects newlines separately and
expects to find a known number of tokens per line.

The `eslBUFFER_EXAMPLE2` example in `esl_buffer.c` is a version of the
x counting program that parses every token instead of every line.

In the `esl_buffer_GetToken()` call, including `\r\n` with `" \t"` in
the separators causes newlines to be treated like delimiters like any
space or tab character. If you omit `\r\n` newline characters from the
separators, then the parser detects them specially anyway; when it
sees a newline instead of a token, it returns `eslEOL` and sets the
point to the next character following the newline.

The `eslBUFFER_EXAMPLE3` example in `esl_buffer.c` shows this,
counting both lines and x's using `esl_buffer_GetToken()`.

What happens if the last line in a text file is missing its terminal
newline? In the example above, the number of lines would be one fewer;
the nonterminated last line wouldn't be counted.
`esl_buffer_GetToken()` would return `eslEOF` on the last line of the
file, rather than `eslEOL` followed by `eslEOF` at its next call as
it'd do if the newline were there.

### reading fixed-width binary input

You can also read fixed-width binary input directly into storage,
including scalar variables, using the `esl_buffer_Read()` call. This
is similar to C's `fread()`:

The `eslBUFFER_EXAMPLE4` example in `esl_buffer.c` writes a binary
tmpfile, then reads it back using some `esl_buffer_Read()` calls.

The `Read()` call needs to know exactly how many bytes `n` it will
read. For variable-width binary input, see the
`esl_buffer_Get()`/`esl_buffer_Set()` calls.

Internally, all inputs are treated by `ESL_BUFFER` as binary input. That
is, platform-dependent newlines are not converted automatically to C
`\n` characters, as would happen when using the C `stdio.h` library to
read an input stream in "text mode". You can freely mix different
types of `esl_buffer_*` parsing calls as you see appropriate.


### a more complicated example, a FASTA parser

The `eslBUFFER_EXAMPLE5` example in `esl_buffer.c` implements a simple
FASTA file parsing function.

This example shows the use of `esl_buffer_Set()` to push characters
back into the parser. When we look for the starting '>', we do a raw
`esl_buffer_Get()`, look at the first character, then call
`esl_buffer_Set()` with `nused=1` to tell the parser we used 1
character of what it gave us. This is an idiomatic usage of the
`esl_buffer_Get()`/`esl_buffer_Set()` pair. The `esl_buffer_Get()`
call doesn't even move the point until the companion
`esl_buffer_Set()` tells it where to move to.

The other idiomatic use of `esl_buffer_Set()` is to implement a "peek"
at a next line or a next token, using a
`esl_buffer_GetLine()`/`esl_buffer_Set()` or
`esl_buffer_GetToken()`/`esl_buffer_Set()` combination. You see this
when we're in the sequence reading loop, we get a line, and we want to
peek at its first character. If it's a '>' we're seeing the start of
the next sequence, so we want to return while leaving the point on the
'>'. To do this, we use `esl_buffer_GetLine()` to get the line, and if
the first char is a '>' we use `esl_buffer_Set()` to push the line
pointer (with 0 used characters) back to the parser.

This example also shows the use of `esl_buffer_FetchTokenAsStr()`
`esl_buffer_FetchLineAsStr()` to copy the name and description
directly to allocated, `\0`-terminated C strings. Note how they
interact: because `esl_buffer_FetchTokenAsStr()` moves the point past
any trailing separator characters to the start of the next token, and
because `esl_buffer_FetchLineAsStr()` doesn't need the point to be at
the start of a line, the `esl_buffer_FetchLineAsStr()` call finds the
description without leading spaces or trailing newline (but with any
trailing spaces).


### using anchors: caller-defined limits on random access

The naive way to enable random access on a sequential stream is to
slurp the whole stream into memory. If the stream is large, this is
memory inefficient. Most of the time we do not need full random
access, but instead need a limited form of it, over a range of some
block of lines, often at the very beginning of the input -- for
instance, the three-pass case of determining format and alphabet from
the start of a sequence file. `ESL_BUFFER` allows the caller to define
an _anchor_ to define a start point in the input that is not allowed
to go away until the caller says so.

Setting an `anchor` (in absolute offset coords in the input,
`0..inputlen-1`) means that `mem[r..n-1]` must not be overwritten by new
input reads, where `r` is the relative position of the anchor in the
buffer's memory (`r = anchor - baseoffset`).  
Setting an anchor does not prevent `mem` from being rebased and/or
reallocated, though.  A new input read may first rebase `mem[r..n-1]`
to `mem[0..n-r-1]` in order to use its current allocation efficiently,
and it may need to reallocate `mem` if the buffer is not large enough
to hold everything starting from the `anchor` position, which can
result in relocation of `mem`.

Because of that, you need to be aware that pointers into ESL_BUFFER
memory (for example, a pointer returned by `esl_buffer_GetLine()`) are
volatile.  Several `esl_buffer` calls may result in rebasing or
relocation of internal memory, invalidating any pointers the caller
may be holding: specifically, `_Get*()`, `_Set()`, `_Fetch*()`,
`_Read()`, and forward `_SetOffset()` calls. If you want to hold on to
positions of lines or tokens, store offsets in the input, not
pointers: use `esl_buffer_GetOffsetFor()` to obtain an offset given a
pointer, and `esl_buffer_GetPointerAt()` to obtain a pointer given an
offset.

If we set an anchor at offset 0 in the input, then the entire input
will be progressively slurped into a larger and larger allocation of
memory as we read sequentially. We are guaranteed to be able to
reposition the buffer anywhere from the anchor to n-1, even in a
normally nonrewindable, nonpositionable stream. If we've read enough to
determine what we need (format, alphabet...), we can release the
anchor, and the buffer's memory usage will stop growing.



The functions that get a defined chunk of memory --
`esl_buffer_GetLine()`, `esl_buffer_GetToken()`, and
`esl_buffer_CopyBytes()` -- set an anchor at the start of the line,
token, or chunk of bytes before they go looking for its end. This
takes advantage of the anchor mechanism to make sure that the buffer
will contain the entire line, token, or chunk of bytes, not just a
truncated part.

The `eslBUFFER_EXAMPLE6` example in `esl_buffer.c` illustrates the use
of an anchor.


## token-based parsing

A _token_ is a substring consisting of characters not in a set of
caller-defined _separator_ characters. Typically, separator characters
might be whitespace (`" \t"`).

Additionally, newlines are always considered to be separators. Tokens
cannot include newlines.

In token-based parsing, we can handle newlines in two ways. Sometimes
we might know exactly how many tokens we expect on the line. Sometimes
we don't care.

If the caller knows exactly how many tokens are expected on each line
of the input, it should not include newline characters in its
separator string. Now, if the caller asks for a token but no token
remains on the line, it will see a special `eslEOL` return code (and
the parser will be positioned at the next character after that
newline). A caller can check for this deliberately with one last call
to `esl_buffer_GetToken()` per line, to be sure that it sees `eslEOL`
rather than an unexpected token.

If the caller doesn't care how many tokens occur on each line, it
should include newline characters (`"\r\n"`) in the separator
string. Then newlines are treated (and skipped) like any other
separator.

Starting from the current buffer position, the procedure for defining
a token is:

* Skip characters in the separator string. (If end-of-file is reached,
  return `eslEOF`.)
* If parser is on a newline, skip past it, and return `eslEOL`. (Note
  that if the caller had newline characters in the separator string,
  the first step already skipped any newline, and no `eslEOL` return is
  possible.)
* Anchor at the current buffer position, `p`.
* From the current point, count characters _not_ in the separator,
  `n`. (Expand/refill the buffer as needed.)
* Define the token: `p[0..n]`.
* Move the current point to the character following the token.

## newline handling

Easel assumes that newlines are encoded as `\n` (UNIX, Mac OS/X) or
`\r\n` (MS Windows).

All streams are opened as binary data. This is necessary to guarantee
a one:one correspondence between data offsets in memory and data
offsets on the filesystem, which we need for file positioning
purposes. It is also necessary to guarantee that we can read text
files that have been produced on a system other than the system we're
reading them on (that we can read Windows text files on a Linux
system, for example).[^1] However, it makes us responsible for
handling system-specific definition of "newline" character(s) in ASCII
text files.

[^1]: That is, the usual ANSI C convention of reading/writing in "text
mode" does not suffice, because it assumes the newlines of the system
we're on, not necessarily the system that produced the file.

## implementation notes

### the state guarantee

An `ESL_BUFFER` is exchangeable and shareable even amongst entirely
different types of parsers because it is virtually always guaranteed to
be in a well-defined state. Specifically:

* `bf->mem[bf->pos]` is ALWAYS positioned at the next byte that a
  parser needs to parse, unless the buffer is at EOF.

* There are ALWAYS at least `pagesize` bytes available to parse,
  provided the input stream has not reached EOF.

### state in different input type modes

There are four types ("modes") of inputs:

| Mode | Description |
|---|---|
| `eslBUFFER_STREAM`   | Standard input.                          |
| `eslBUFFER_CMDPIPE` | Output piped from a command.             |
| `eslBUFFER_FILE`    | A `FILE` being streamed.                 |
| `eslBUFFER_STRING`  | A string or memory.                      |

The main difference between modes is whether the input is being read
into the buffer's memory in chunks, or whether the buffer's memory
effectively contains the entire input:

|              | `STDIN, CMDPIPE, FILE` | `STRING` |
|---|---|---|
| `mem`        | input chunk: `mem[0..n-1]` is `input[baseoffset..baseoffset+n-1]` | entire input: `mem[0..n-1]` is `input[0..n-1]` |
| `n`          | current chunk size | entire input size (exclusive of `\0` on a `STRING`) |
| `balloc`     | $>0$; `mem` is reallocatable | 0; `mem` is not reallocated |
| `fp`         | open; `feof(fp) = TRUE` near EOF | `NULL` |
| `baseoffset` | offset of byte `mem[0]` in input | 0 |

(For `CMDPIPE`, `fp` becomes `NULL` and `balloc` becomes 0 in the
special case of a short read, which means that the entire input (or
remaining input) was successfully read in a single (or final)
`fread()`.)

### behavior at end-of-input ("end-of-file", EOF)

The buffer can three kinds of states with respect to how near to EOF
it is, as follows.

During normal parsing, `bf->n - bf->pos >= bf->pagesize`:

```
  mem->  {[. . . . . . . . . . . . . . . .] x x x x}
           ^ baseoffset    ^ pos            ^ n   ^ balloc
                          [~ ~ ~ ~ ~ ~ ~ ~]
                          n-pos >= pagesize
```

As input is nearing EOF, and we are within last <pagesize> bytes,
`bf->n - bf->pos < bf->pagesize`:

```
 mem->  {[. . . . . . . . . . . . . . . .] x x x x}
          ^ baseoffset              ^ pos  ^ n   ^ balloc
```

In modes where we are reading input in chunks
(`eslBUFFER_STREAM`, `eslBUFFER_CMDPIPE` `eslBUFFER_FILE`),
`feof(bf->fp)` becomes `TRUE` when the buffer nears EOF.

When the input is entirely EOF, then `bf->pos == bf->n`:

```
  mem->  {[. . . . . . . . . . . . . . . .] x x x x}
           ^ baseoffset                     ^ n   ^ balloc
                                            ^ pos
```

### the use of `esl_pos_t`

All integer variables for a position or length in memory or in a file
are of type `esl_pos_t`. In POSIX, memory positions are an unsigned
integer type `size_t`, and file positions are a signed integer type
`off_t`. Easel wants to assure an integer type that we can safely cast
to either `size_t` or `off_t`, and in which we can safely store a
negative number as a status flag (such as -1 for "currently
unset"). `esl_pos_t` is defined as the largest signed integer type that
can be safely cast to `size_t` or `off_t`.
