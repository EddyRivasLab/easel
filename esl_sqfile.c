/* Unaligned sequence file i/o.
 * 
 * Contents:
 *    1. Opening an <ESL_SQFILE>, in text or digital mode.
 *    2. Guessing the alphabet
 *    3. Sequence reading (sequential)
 *    4. Sequence reading (sequential/parallel)
 *    5. Sequence writing.
 *    6. Miscellaneous functions
 *    7. Sequence/subsequence fetching, random access [with <ssi>]
 *    8. Sequence database caching.
 *    9. Internal functions (all formats)
 *   10. Internal functions (chunked parallel input)
 *   11. Internal functions (FASTA)
 *   12. Internal functions (EMBL)
 *   13. Internal functions (UniProt)
 *   14. Internal functions (GenBank)
 *   15. Internal functions (daemon)
 *   16. Internal functions (hmmpgmd)
 *   17. Benchmark driver.
 *   18. Unit tests.
 *   19. Test driver.
 *   20. Examples.
 * 
 * This module shares remote evolutionary homology with Don Gilbert's
 * seminal, public domain ReadSeq package - though the last common
 * ancestor was circa 1991 and few recognizable vestiges
 * remain. Thanks Don!
 *
 */
#include <esl_config.h>

#include <stdarg.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <ctype.h>
#ifdef HAVE_STRINGS_H
#include <strings.h>		// POSIX strcasecmp() 
#endif

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_dsq.h"
#include "esl_mem.h"
#include "esl_msa.h"
#include "esl_msafile.h"
#include "esl_sqfile.h"
#include "esl_sq.h"
#include "esl_ssi.h"

/* Internal functions for opening an ESL_SQFILE */
static int  sqfile_open(const char *filename, int format, const char *env, ESL_SQFILE **ret_sqfp);
static int  sqfile_init        (ESL_SQFILE *sqfp);
static int  sqfile_configure   (ESL_SQFILE *sqfp);
static int  sqfile_guess_format(ESL_SQFILE *sqfp);
static int  sqfile_to_buffer   (ESL_SQFILE *sqfp, ESL_BUFFER **ret_bf);
static int  sqfile_from_buffer (ESL_BUFFER *bf,   ESL_SQFILE *sqfp);

/* Internal functions shared by parsers. */
static int  loadmem  (ESL_SQFILE *sqfp);
static int  loadbuf  (ESL_SQFILE *sqfp);
static int  nextchar (ESL_SQFILE *sqfp, char *ret_c);
static int  seebuf   (ESL_SQFILE *sqfp, ESL_SQ *sq, int64_t maxn, int64_t *opt_nres);
static int  read_seq (ESL_SQFILE *sqfp, ESL_SQ *sq);
static int  read_nres(ESL_SQFILE *sqfp, ESL_SQ *sq, int64_t nskip, int64_t nres, int64_t *opt_actual_nres);
static int  check_sq_mode(const ESL_SQFILE *sqfp, const ESL_SQ *sq);
static int  skip_whitespace(ESL_SQFILE *sqfp);
static int  burn_window_eod(ESL_SQFILE *sqfp, ESL_SQ *tmpsq, int64_t start, int W);
static int  convert_sq_to_msa(ESL_SQ *sq, ESL_MSA **ret_msa);
static int  parse_taxid(const char *s, const char *prefix, int32_t *ret_taxid);
static void sqfile_errmsg(ESL_SQFILE *sqfp, const char *format, ...);

/* Internal functions: chunked parallel input */
static int  chunk_grow  (ESL_SQFILE_CHUNK *chu, int64_t nmin);
static int  chunk_append(ESL_SQFILE_CHUNK *chu, const char *s, int64_t n);

/* EMBL format */
static void config_embl(ESL_SQFILE *sqfp);
static void inmap_embl (ESL_SQFILE *sqfp, const ESL_DSQ *abc_inmap);
static int  header_embl(ESL_SQFILE *sqfp, ESL_SQ *sq);
static int  end_embl   (ESL_SQFILE *sqfp, ESL_SQ *sq);

/* UniprotKB format (EMBL-like; shares inmap_embl(), end_embl()) */
static void  config_uniprot   (ESL_SQFILE *sqfp);
static int   header_uniprot   (ESL_SQFILE *sqfp, ESL_SQ *sq);
static int   idline_is_uniprot(const char *s);
static int   uniprot_cat(char **dest, const char *key, const char *val);
static void  uniprot_tidy(char *s, char endc);
static void  uniprot_species(char *os);
static char *uniprot_gene(char *gn);

/* GenBank format; also DDBJ */
static void config_genbank(ESL_SQFILE *sqfp);
static void inmap_genbank (ESL_SQFILE *sqfp, const ESL_DSQ *abc_inmap);
static int  header_genbank(ESL_SQFILE *sqfp, ESL_SQ *sq);
static int  end_genbank   (ESL_SQFILE *sqfp, ESL_SQ *sq);

/* FASTA format */
static void config_fasta(ESL_SQFILE *sqfp);
static void inmap_fasta (ESL_SQFILE *sqfp, const ESL_DSQ *abc_inmap);
static int  header_fasta(ESL_SQFILE *sqfp, ESL_SQ *sq);
static int  end_fasta   (ESL_SQFILE *sqfp, ESL_SQ *sq);

/* daemon format */
static void config_daemon(ESL_SQFILE *sqfp);
static void inmap_daemon (ESL_SQFILE *sqfp, const ESL_DSQ *abc_inmap);
static int  end_daemon   (ESL_SQFILE *sqfp, ESL_SQ *sq);

/* HMMPGMD format */
static int  fileheader_hmmpgmd(ESL_SQFILE *sqfp);



/* ESL_SQFILE_FAIL(), ESL_SQFILE_XFAIL()
 *
 * Like ESL_{FAIL|XFAIL}(), specialized for parse errors in <sqfp>:
 * error message in <sqfp->errbuf> ends with where the error is,
 * " at line: <n>" or " at byte offset: <n>". See sqfile_errmsg().
 */
#define ESL_SQFILE_FAIL(code, sqfp, ...)  do { sqfile_errmsg((sqfp), __VA_ARGS__); return (code); } while (0)
#define ESL_SQFILE_XFAIL(code, sqfp, ...) do { status = (code); sqfile_errmsg((sqfp), __VA_ARGS__); goto ERROR; } while (0)




/*****************************************************************
 * 1. Opening an <ESL_SQFILE>, in text or digital mode.
 *****************************************************************/ 

/* Function:  esl_sqfile_Open()
 * Synopsis:  Open a sequence file <filename> for reading. 
 *
 * Purpose:   Open a sequence file <filename> for reading. 
 *            The opened <ESL_SQFILE> is returned through <ret_sqfp>.
 * 
 *            The format of the file is asserted to be <format> (for
 *            example, <eslSQFILE_FASTA>). If <format> is
 *            <eslSQFILE_UNKNOWN> then the format will be autodetected.
 *            
 *            If <env> is non-NULL, it is the name of an environment
 *            variable that contains a colon-delimited list of
 *            directories in which we may find this <filename>.
 *            For example, if we had 
 *            <setenv SEQDB /databases/uniprot:/databases/genomes/>
 *            in the environment, a database search application
 *            could pass "SEQDB" as <env>.
 *
 *            There are two special cases for <filename>. If
 *            <filename> is "-", the sequence data are read from a
 *            <stdin> pipe. If <filename> ends in ".gz", the file is
 *            assumed to be compressed with <gzip>, and it is opened
 *            by a pipe from <gzip -dc>. Reading gzip files only works
 *            on POSIX-compliant systems that have pipes
 *            (specifically, the POSIX.2 popen() call). A stdin
 *            stream is not seekable or reopenable. A gzipped file
 *            is reopenable, but the stream is not seekable.
 *            
 * Returns:   <eslOK> on success, and <*ret_sqfp> points to a new
 *            open <ESL_SQFILE>. Caller deallocates this object with
 *            <esl_sqfile_Close()>. 
 *            
 *            Returns <eslENOTFOUND> if <filename> can't be opened for
 *            any reason.
 *            
 *            Returns <eslEFORMAT> if the file is empty, or if format
 *            autodetection was attempted and the format can't be
 *            determined.
 *
 *            On any error condition, <*ret_sqfp> is returned NULL.
 *             
 * Throws:    <eslEMEM> on allocation failure.
 */
int
esl_sqfile_Open(const char *filename, int format, const char *env, ESL_SQFILE **ret_sqfp)
{
  return sqfile_open(filename, format, env, ret_sqfp);
}



/* Function:  esl_sqfile_OpenDigital()
 * Synopsis:  Open an <ESL_SQFILE> for digital input.
 *
 * Purpose:   Same as <esl_sqfile_Open()>, but we will expect all
 *            sequence input to conform to the digital alphabet <abc>.
 *            
 *            Normally, after opening the sequence file in digital
 *            mode, you'd read sequence into a digital <ESL_SQ>.
 *            However, you don't actually have to. The state of the
 *            <ESL_SQ> controls how the input is stored; the state of
 *            the <ESL_SQFILE> controls how the input is validated.
 *            
 * Returns:   <eslOK> on success, and <*ret_sqfp> points to a new
 *            open <ESL_SQFILE>.
 *            
 *            Returns <eslENOTFOUND> if <filename> can't be opened.
 *            Returns <eslEFORMAT> if the file is empty, or if
 *            autodetection is attempted and the format can't be
 *            determined.  On any error conditions, <*ret_sqfp> is
 *            returned NULL.
 *             
 * Throws:    <eslEMEM> on allocation failure.
 */
int
esl_sqfile_OpenDigital(const ESL_ALPHABET *abc, const char *filename, int format, const char *env, ESL_SQFILE **ret_sqfp)
{
  int status;

  if ((status = sqfile_open(filename, format, env, ret_sqfp)) != eslOK) goto ERROR;
  if ((status = esl_sqfile_SetDigital(*ret_sqfp, abc))        != eslOK) goto ERROR;
  return eslOK;

 ERROR:
  esl_sqfile_Close(*ret_sqfp);
  *ret_sqfp = NULL;
  return status;
}


/* Function:  esl_sqfile_SetDigital()
 * Synopsis:  Set an open <ESL_SQFILE> to read in digital mode.
 *
 * Purpose:   Given an <ESL_SQFILE> that's already been opened,
 *            configure it to expect subsequent input to conform
 *            to the digital alphabet <abc>.
 *            
 *            Calling <esl_sqfile_Open(); esl_sqfile_SetDigital()> is
 *            equivalent to <esl_sqfile_OpenDigital()>. The two-step
 *            version is useful when you need a
 *            <esl_sqfile_GuessAlphabet()> call in between, guessing
 *            the file's alphabet in text mode before you set it to
 *            digital mode.
 *
 * Returns:   <eslOK> on success.
 */
int
esl_sqfile_SetDigital(ESL_SQFILE *sqfp, const ESL_ALPHABET *abc)
{
  if (! esl_sqfile_IsAlignment(sqfp->format))
    {
      switch (sqfp->format) {
      case eslSQFILE_EMBL:       inmap_embl   (sqfp, abc->inmap); break;
      case eslSQFILE_UNIPROT:    inmap_embl   (sqfp, abc->inmap); break;
      case eslSQFILE_GENBANK:    inmap_genbank(sqfp, abc->inmap); break;
      case eslSQFILE_DDBJ:       inmap_genbank(sqfp, abc->inmap); break;
      case eslSQFILE_FASTA:      inmap_fasta  (sqfp, abc->inmap); break;
      case eslSQFILE_DAEMON:     inmap_daemon (sqfp, abc->inmap); break;
      case eslSQFILE_HMMPGMD:    inmap_fasta  (sqfp, abc->inmap); break;
      default:                   ESL_EXCEPTION(eslEINCONCEIVABLE, "no such seqfile format");
      }
    }
  else
    esl_msafile_SetDigital(sqfp->afp, abc);

  sqfp->do_digital = TRUE;
  sqfp->abc        = abc;
  return eslOK;
}

/* Function:  esl_sqfile_OpenStream()
 * Synopsis:  "Open" an existing stream for parsing
 * Incept:    SRE, Tue 27 Oct 2026
 *
 * Purpose:   Given an open stream <fp> for reading, create
 *            a new <ESL_SQFILE> that wraps around it. Caller is
 *            responsible for closing the <*ret_sqfp>,
 *            and is also responsible for closing the <fp>.
 *
 *            <filename> is optional. If provided, it must be a full
 *            path to a readable file that could be opened with
 *            <esl_sqfile_Open()>; it's just that for whatever reason,
 *            the caller has already opened it. If <filename> is
 *            provided, then suffix-based format autodetection will be
 *            done, and an SSI index for the <filename> can be opened
 *            by the caller later with esl_sqfile_OpenSSI().
 *
 *            The <fp> is at position 0; nothing has been read from it
 *            yet.
 *            
 *            This is here to support pyhmmer, where
 *            pyhmmer.easel.SequenceFile() accepts not just files but
 *            any Python file-like object (including both open files
 *            and nonrewindable streams).
 *
 * Args:      fp       : open stream, at position 0
 *
 *            filename : (optional) path to file that, if opened,
 *                       would be <fp>; or NULL.
 *
 *            format   : asserted file format (such as eslSQFILE_FASTA);
 *                       or eslSQFILE_UNKNOWN to autodetect format
 * 
 *            ret_sqfp : RETURN: ptr to the newly opened <sqfp>
 *
 * Returns:   <eslOK> on success.
 *
 *            <eslENOTFOUND> if <filename> was provided but can't be
 *            opened for reading.
 *
 *            <eslEFORMAT> if file is empty, or format autodetection
 *            was attempted and format can't be determined.
 *
 *            On any error condition, <*ret_sqfp> is returned NULL.
 *
 * Throws:    <eslEMEM> on allocation failure.
 *            <eslEINVAL> if <fp> isn't at position 0.
 */
int
esl_sqfile_OpenStream(FILE *fp, const char *filename, int format, ESL_SQFILE **ret_sqfp)
{
  ESL_SQFILE *sqfp = NULL;
  ESL_BUFFER *bf   = NULL;
  off_t       pos;
  int         status;


  /* Allocate and initialize the ESL_SQFILE structure
   */
  ESL_ALLOC(sqfp, sizeof(ESL_SQFILE));
  if ((status = sqfile_init(sqfp)) != eslOK) goto ERROR;
  sqfp->format    = format;
  sqfp->fp        = fp;

  pos = ftello(sqfp->fp);  // will be -1 if <fp> is not seekable; 0 if it is
  if      (pos == 0)  sqfp->is_seekable = TRUE;
  else if (pos == -1) sqfp->is_seekable = FALSE;
  else ESL_XEXCEPTION(eslEINVAL, "esl_sqfile_OpenStream()'s <fp> is not at its start");

  /* Record the optional <filename>. <filename> must exist, if provided. */
  if (filename)
    {
      if (! esl_FileExists(filename)) { status = eslENOTFOUND; goto ERROR; }
      if ((status = esl_strdup(filename, -1, &(sqfp->filename))) != eslOK )  goto ERROR;
      sqfp->mode = eslSQFILE_FILESTREAM;
    }
  else
    {
      if ((status = esl_strdup("-", -1, &(sqfp->filename))) != eslOK) goto ERROR;  // <filename> has to be something, at least for callers writing diagnostic error msgs
      sqfp->mode = eslSQFILE_STREAM;
    }

  /* If <format> is asserted as an MSA file format, wrap the <fp> into
   * an ESL_BUFFER and open <afp>. Otherwise, just use <fp> for input.
   */
  if (esl_sqfile_IsAlignment(sqfp->format))
    {
      if ((status = sqfile_to_buffer(sqfp, &bf)) != eslOK) goto ERROR;
      if ((status = esl_msafile_OpenBuffer(/*byp_abc=*/NULL, bf, sqfp->format, /*fmtd=*/NULL, &(sqfp->afp))) != eslOK) goto ERROR;
      sqfp->is_seekable = FALSE;
      ESL_DASSERT1(( sqfp->format == sqfp->afp->format ));
    }

  /* The rest is shared with normal sqfile opening, including format autodetection */
  if ((status = sqfile_configure(sqfp)) != eslOK) goto ERROR;
  
  *ret_sqfp = sqfp;
  return eslOK;

 ERROR:
  esl_sqfile_Close(sqfp);
  *ret_sqfp = NULL;
  return status;
}



/* Function:  esl_sqfile_Close()
 * Synopsis:  Close a sequence file.
 *
 * Purpose:   Closes an open <sqfp>.
 *
 * Returns:   (void).
 */
void
esl_sqfile_Close(ESL_SQFILE *sqfp)
{
  if (sqfp)
    {
      if (sqfp->mode == eslSQFILE_FILE && sqfp->fp) fclose(sqfp->fp);
#ifdef HAVE_POPEN
      if (sqfp->mode == eslSQFILE_GZIP && sqfp->fp) pclose(sqfp->fp);
#endif
      if (sqfp->mode != eslSQFILE_MEM) free(sqfp->mem);  // in MEM mode, <mem> is borrowed from the caller

      if (sqfp->balloc > 0) free(sqfp->buf);
      if (sqfp->ssi)        esl_ssi_Close(sqfp->ssi);
      if (sqfp->afp)        esl_msafile_Close(sqfp->afp);
      if (sqfp->msa)        esl_msa_Destroy(sqfp->msa);

      free(sqfp->filename);
      free(sqfp->ssifile);
      free(sqfp);
    }
  return;
}

/* sqfile_open():
 *
 * This routine actually opens a file as an
 * ESL_SQFILE. esl_sqfile_Open() and esl_sqfile_OpenDigital() are just
 * wrappers around it.
 *
 * sqfile_open() opens based on a filename argument, and
 * esl_sqfile_OpenStream() opens an ESL_SQFILE based around an
 * already-open `FILE *` stream argument. They share sqfile_init() and
 * sqfile_configure() at their start and end.
 *
 * <stdin> can be opened either way, but it's sqfile_open() that
 * implements the Easel convention of handling "-" as stdin and
 * opening "*.gz" through a `gzip -dc` pipe.
 */
static int
sqfile_open(const char *filename, int format, const char *env, ESL_SQFILE **ret_sqfp)
{
  ESL_SQFILE *sqfp   = NULL;
  char       *cmd    = NULL;
  char       *sfx    = NULL;  // ptr to ".gz" suffix of <filename>, if there is one (inclusive of '.')
  esl_pos_t   nsfx   = 0;     // length of ".gz" suffix if there is one (i.e. 3), or 0 if not
  int         status;

  /* Allocate and initialize the ESL_SQFILE structure
   */
  ESL_ALLOC(sqfp, sizeof(ESL_SQFILE));
  if ((status = sqfile_init(sqfp)) != eslOK)  goto ERROR;
  sqfp->format = format;  // <format> itself is never used again; only sqfp->format from now on.

  /* Find path to <filename> (watching out for "-" meaning stdin),
   * checking <env> variable for a colon-delimited list of dirs if
   * <filename> isn't in current working dir.
   *
   * Store path to file we're going to open in <sqfp->filename>.
   *
   * Check if file has a .gz extension; if it does, we'll be opening a
   * `gzip -dc` pipe to it. Because we check that a esl_FileExists()
   * or esl_FileEnvOpen() call succeeds, we know <filename.gz> exists
   * and is readable.
   * 
   */
  if (strcmp(filename, "-") == 0)
    {
      if ((status = esl_strdup("-", -1, &(sqfp->filename))) != eslOK) goto ERROR; 
      sqfp->mode        = eslSQFILE_STREAM;
      sqfp->is_seekable = FALSE;
    }
  else
    {
      if (esl_FileExists(filename)) { if ((status = esl_strdup(filename, -1, &(sqfp->filename)))             != eslOK) goto ERROR; }
      else                          { if ((status = esl_FileEnvOpen(filename, env, NULL, &(sqfp->filename))) != eslOK) goto ERROR; }

      if (esl_file_Extension(sqfp->filename, /*n_ignore=*/0, &sfx, &nsfx) == eslOK &&
          esl_memstrcmp(sfx, nsfx, ".gz") == TRUE)
        {
          sqfp->mode        = eslSQFILE_GZIP; 
          sqfp->is_seekable = FALSE;
        }
      else
        {
          sqfp->mode        = eslSQFILE_FILE;
          sqfp->is_seekable = TRUE; 
        }
    }


  /* Open either <sqfp->fp> (for unknown or unaligned formats) or
   * <sqfp->afp> (for asserted MSA formats).
   * 
   * If we know the format is an MSA file instead of an unaligned
   * format, immediately open it as an MSA file <sqfp->afp>, and
   * bypass any use of <sqfp->fp>. esl_msa handles stdin and gzip'ed
   * .gz MSA files itself.
   *
   * Else, if format is unknown or asserted unaligned, we'll need an open
   * <sqfp->fp>. (For an MSA file, we will switch to <sqfp->afp> later,
   * after format autodetection.)
   */
  if (esl_sqfile_IsAlignment(sqfp->format))
    {
      if ((status = esl_msafile_Open(NULL, sqfp->filename, NULL, sqfp->format, NULL, &(sqfp->afp))) != eslOK) goto ERROR;
      sqfp->format = sqfp->afp->format;
      sqfp->is_seekable = FALSE;
    }
  else
    {
      if      (sqfp->mode == eslSQFILE_STREAM) sqfp->fp = stdin;
      else if (sqfp->mode == eslSQFILE_GZIP)
        {
          if ((status = esl_sprintf(&cmd, "gzip -dc %s", sqfp->filename)) != eslOK) goto ERROR; 
          if ((sqfp->fp = popen(cmd, "r")) == NULL)   // FIXME: this is a security problem; see plan
            { status = eslENOTFOUND; goto ERROR; }
        }
      else {
        if ((sqfp->fp = fopen(sqfp->filename, "r")) == NULL) { status = eslENOTFOUND; goto ERROR; }
      }
    }

  /* The rest, including format autodetection, is shared with _OpenStream() */
  if ((status = sqfile_configure(sqfp)) != eslOK) goto ERROR;
  free(cmd);
  *ret_sqfp = sqfp;
  return eslOK;

 ERROR:
  free(cmd);
  esl_sqfile_Close(sqfp); 
  *ret_sqfp = NULL;
  return status;
}


/* sqfile_init()
 * Initialize a newly opened ESL_SQFILE.
 * Just to pull a verbose block of routine code out of sqfile_open().
 * Matches order of elements in ESL_SQFILE as declared in esl_sqfile.h.
 */
static int
sqfile_init(ESL_SQFILE *sqfp)
{
  sqfp->filename         = NULL;
  sqfp->fp               = NULL;
  sqfp->errbuf[0]        = '\0';

  sqfp->mode             = eslSQFILE_UNSET;
  sqfp->is_seekable      = FALSE;

  sqfp->do_digital       = FALSE;
  sqfp->abc              = NULL;

  sqfp->format           = eslSQFILE_UNKNOWN;
  sqfp->is_linebased     = FALSE;
  sqfp->eof_is_ok        = FALSE;
  sqfp->parse_header     = NULL;
  sqfp->parse_end        = NULL;
  sqfp->recstart         = NULL;

  sqfp->mem              = NULL;
  sqfp->allocm           = 0;
  sqfp->mn               = 0;
  sqfp->mpos             = 0;
  sqfp->moff             = -1;
  sqfp->is_recording     = FALSE;

  sqfp->buf              = NULL;
  sqfp->boff             = 0;
  sqfp->balloc           = 0;
  sqfp->nc               = 0;
  sqfp->bpos             = 0;
  sqfp->L                = 0;
  sqfp->linenumber       = 1;
  sqfp->bookmark_offset  = 0;
  sqfp->bookmark_linenum = 0;

  sqfp->afp              = NULL;
  sqfp->msa              = NULL;
  sqfp->idx              = -1;

  sqfp->ssifile          = NULL;
  sqfp->rpl              = -1; 
  sqfp->bpl              = -1; 
  sqfp->prvrpl           = -1; 
  sqfp->prvbpl           = -1; 
  sqfp->currpl           = -1;
  sqfp->curbpl           = -1;
  sqfp->maxrpl           = -1;
  sqfp->maxbpl           = -1;
  sqfp->maxgap           = -1;
  sqfp->ssi              = NULL;

  return eslOK;
}

/* sqfile_configure()
 * Finish configuring a new ESL_SQFILE
 *
 * This is shared by sqfile_open() and esl_sqfile_OpenStream().
 *
 * <sqfp> has been initialized with sqfile_init(); <filename> and
 * <mode> have been set; and either <fp> is open (for as-yet
 * unknown or asserted unaligned) or <afp> is (for asserted MSA
 * formats). <sqfp->format> may be known or unknown. Nothing has been
 * read yet.
 *
 * Returns:  <eslOK> on success.
 *           <eslEFORMAT> if format can't be recognized, asserted format is invalid, or file empty
 *
 * Throws:   <eslEMEM> on allocation failure
 *           <eslEINVAL> on unexpected state of <sqfp>
 */
static int
sqfile_configure(ESL_SQFILE *sqfp)
{
  int status;
  
  /* If we don't know the format yet, try to autodetect it now.
   */
  if (sqfp->format == eslSQFILE_UNKNOWN)
    {
      if ((status = sqfile_guess_format(sqfp)) != eslOK) return status;
    }

  /* Configure the <sqfp>'s parser and inmaps for this format. */
  if ( ! esl_sqfile_IsAlignment(sqfp->format)) 
    {
      switch (sqfp->format) {
      case eslSQFILE_EMBL:     config_embl(sqfp);    inmap_embl(sqfp,    NULL);   break;
      case eslSQFILE_UNIPROT:  config_uniprot(sqfp); inmap_embl(sqfp,    NULL);   break;  // UniProtKB formats share inmap_embl()
      case eslSQFILE_GENBANK:  config_genbank(sqfp); inmap_genbank(sqfp, NULL);   break;
      case eslSQFILE_DDBJ:     config_genbank(sqfp); inmap_genbank(sqfp, NULL);   break;
      case eslSQFILE_FASTA:    config_fasta(sqfp);   inmap_fasta(sqfp,   NULL);   break;
      case eslSQFILE_DAEMON:   config_daemon(sqfp);  inmap_daemon(sqfp,  NULL);   break;
      case eslSQFILE_HMMPGMD:  config_fasta(sqfp);   inmap_fasta(sqfp,   NULL);   break;
      default: return eslEFORMAT;
      }

      /* Preload the first line or chunk of file. */
      status = loadbuf(sqfp);
      if      (status == eslEOF) return eslEFORMAT; 
      else if (status != eslOK)  return status;

      /* hmmpgmd is a special case: we need to skip first line before parsing it.
       * generalize that a little: this could be a section for parsing a file header,
       * and leaving the buf positioned at the first char of the first record
       * (just as expected if there's no file header)
       */
      switch (sqfp->format) {
      case eslSQFILE_HMMPGMD:   status = fileheader_hmmpgmd(sqfp); break;
      default:                  status = eslOK;                    break;
      }
      if (status != eslOK) return status;
    }
  else
    {
      sqfp->is_linebased = TRUE;
      sqfp->eof_is_ok    = FALSE; // no-op for msa's 
      sqfp->parse_header = NULL;  // no-op for msa's 
      sqfp->parse_end    = NULL;  // no-op for msa's 
    }

  return eslOK;
}


/* sqfile_guess_format()
 * Guess the format of a newly opened <ESL_SQFILE>.
 *
 * Try to guess the sequence file format of <sqfp>; if successful, set
 * format code in <sqfp->format>. No data have been read into <sqfp>
 * when we start; when we return, <sqfp> has buffered the start of the
 * input in its memory, and rewound to position 0, ready to parse the
 * complete input, even if it is a nonrewindable stream or .gz file.
 *            
 * First we attempt to guess unaligned formats based on the
 * <sqfp->filename> suffix. <*.fa>, <*.faa>, <*.fna> are assumed to be
 * in FASTA format; <*.gb> is assumed to be in GenBank format.
 *            
 * If that fails, we attempt to guess based on peeking at the first
 * nonblank and noncomment line of <filename>. If the line starts with
 * $>$ (possibly preceded by ; comment lines) we assume FASTA format;
 * if the line starts with <ID>, we assume UniProt format if the line
 * ends with a length in AA, else EMBL format; if the line starts with
 * <LOCUS> or it contains the string <Genetic Sequence Data Bank> we
 * assume GenBank format.
 *            
 * If that fails, it may be an MSA file. esl_sqfile and esl_msafile
 * currently use different input buffer implementations (esl_msafile
 * is more advanced, using ESL_BUFFER; esl_sqfile is older), so we
 * build a temporary interface between the two. First convert the
 * <sqfp->fp> to an ESL_BUFFER, rewind to position 0 in the input
 * buffer, and call esl_msafile_GuessFileFormat().  If it's an MSA
 * file, call esl_msafile_OpenBuffer() and rejigger the state of the
 * ESL_SQFILE to read <sqfp->afp> instead of <sqfp->fp>. If it's not
 * an MSA file format, then restore the ESL_SQFILE to reading from
 * <fp> and <mem> before returning <eslEFORMAT>. Whatever the
 * autodetector(s) read ahead is still in <sqfp->mem>, and we rewind
 * to position 0 in that input.
 *            
 * Returns:   <eslOK> on success, and <sqfp->format> is set to a valid
 *            sequence file format code, such as <eslSQFILE_FASTA>.
 *            For MSA file formats, the <sqfp> has been reconfigured
 *            to read that MSA file through <sqfp->afp>, not
 *            <sqfp->fp> and <sqfp->mem>.  No matter what the
 *            autodetectors had to read ahead, the <sqfp> is
 *            positioned back to the start of the input (even for
 *            nonrewindable streams and .gz files).
 *            
 *            <eslEFORMAT> if we couldn't autodetect the format of
 *            <sqfp> by peeking at the start of the input, or if there
 *            was no data. Now whatever we peeked at from the start of
 *            the input <sqfp->fp> is still in <sqfp->mem>, we rewind
 *            <sqfp> to position 0, a message about the format
 *            autodetection failure is in <sqfp->errbuf>, and
 *            <sqfp->format> is <eslSQFILE_UNKNOWN>.
 *            
 * Throws:    <eslEMEM> on allocation failure.
 *            <eslEINVAL> if <sqfp> isn't at the start of the stream.
 */
static int
sqfile_guess_format(ESL_SQFILE *sqfp)
{
  ESL_BUFFER *bf            = NULL;
  int         nheader_fasta = 0;
  char       *sfx           = NULL;
  esl_pos_t   nsfx;
  ESL_MSAFILE_FMTDATA fmtd;
  int         status;

  /* Suffix-based guessing, if we have a <sqfp->filename> 
   * If this succeeds, we'll return eslOK below, leaving <sqfp> at position 0.
   *
   * Detect FASTA-like aligned FASTA and A2M|A3M files by suffix and
   * don't let them get to the first-line-based autodetection of `>`,
   * or they'll be misidentified as unaligned FASTA. This is a little
   * fragile. If an AFA or A2M|A3M file doesn't have a canonical
   * suffix, it will get incorrectly autodetected.
   *
   * Other MSA file suffixes will be autodetected later by a
   * esl_msafile_OpenBuffer() call.
   */
  if (strcmp(sqfp->filename, "-") != 0)
    {
      esl_file_Extension(sqfp->filename, 0, &sfx, &nsfx);
      if (esl_memstrcmp(sfx, nsfx, ".gz")) esl_file_Extension(sqfp->filename, 3, &sfx, &nsfx);  // watch out for .gz suffix, back up one suffix
      if (sfx)
        {
          if      (esl_memstrcmp(sfx, nsfx, ".fa"))     sqfp->format = eslSQFILE_FASTA;
          else if (esl_memstrcmp(sfx, nsfx, ".faa"))    sqfp->format = eslSQFILE_FASTA;
          else if (esl_memstrcmp(sfx, nsfx, ".fna"))    sqfp->format = eslSQFILE_FASTA;
          else if (esl_memstrcmp(sfx, nsfx, ".gb"))     sqfp->format = eslSQFILE_GENBANK;
          else if (esl_memstrcmp(sfx, nsfx, ".afa"))    sqfp->format = eslMSAFILE_AFA;
          else if (esl_memstrcmp(sfx, nsfx, ".afasta")) sqfp->format = eslMSAFILE_AFA;
          else if (esl_memstrcmp(sfx, nsfx, ".a2m"))    sqfp->format = eslMSAFILE_A2M;
          else if (esl_memstrcmp(sfx, nsfx, ".a3m"))    sqfp->format = eslMSAFILE_A2M;
        }
    }

  /* If we autodetected by suffix, return success now.
   * For MSA's, convert sqfile to read from <sqfp->afp>, not <sqfp->fp>.
   */
  if (esl_sqfile_IsAlignment(sqfp->format))
    {
      if ((status = sqfile_to_buffer(sqfp, &bf)) != eslOK) goto ERROR;
      if ((status = esl_msafile_OpenBuffer(/*byp_abc=*/NULL, bf, sqfp->format, /*fmtd=*/NULL, &(sqfp->afp))) != eslOK) goto ERROR;
      sqfp->is_seekable = FALSE;
      ESL_DASSERT1(( sqfp->format == sqfp->afp->format ));
      return eslOK;
    }
  else if (sqfp->format != eslSQFILE_UNKNOWN) return eslOK; 

  /* If suffix-based guessing didn't work, peek into the stream; 
   * turn recording on, and set for line based input while we do this.
   */
  if (sqfp->is_recording == -1) ESL_XEXCEPTION(eslEINVAL, "sq file already too advanced");
  sqfp->is_recording = TRUE;
  sqfp->is_linebased = TRUE;
  status = loadbuf(sqfp);
  if      (status == eslEOF) ESL_XFAIL(eslEFORMAT, sqfp->errbuf, "No data found in esl_sqfile input stream");
  else if (status != eslOK)  goto ERROR;
  // now sqfp->buf is a line of the file 

  /* get first nonblank line (and noncomment, in the case of FASTA with metadata*/
  while (esl_str_IsBlank(sqfp->buf) || sqfp->buf[0] == ';')
    {
      if (sqfp->buf[0] == ';') nheader_fasta++;
      status = loadbuf(sqfp);
      if      (status == eslEOF) ESL_XFAIL(eslEFORMAT, sqfp->errbuf, "No non-blank, non-comment data found in file");
      else if (status != eslOK)  goto ERROR;
    } 

  /* formats that can be determined from the first (nonblank, noncomment) line: */
  if      (*(sqfp->buf) == '>')                                                       sqfp->format = eslSQFILE_FASTA;
  else if (!nheader_fasta && strncmp(sqfp->buf, "ID   ", 5)    == 0)                  sqfp->format = (idline_is_uniprot(sqfp->buf) ? eslSQFILE_UNIPROT : eslSQFILE_EMBL);
  else if (!nheader_fasta && strncmp(sqfp->buf, "LOCUS   ", 8) == 0)                  sqfp->format = eslSQFILE_GENBANK;
  else if (!nheader_fasta && strstr(sqfp->buf, "Genetic Sequence Data Bank") != NULL) sqfp->format = eslSQFILE_GENBANK;
  else sqfp->format = eslSQFILE_UNKNOWN;

  /* Whether we've been able to determine the format or not, reset
   * sqfp. Turn off linebased mode. Leave recording on for the MSA
   * format detection guesser. Leave sqfp->mem alone, and set
   * sqfp->mpos back to the start of the file's data (position 0).
   * Reset the line number too; peeking at lines advanced it.
   */
  free(sqfp->buf);
  sqfp->mpos         = 0;
  sqfp->is_linebased = FALSE;
  sqfp->buf          = NULL;
  sqfp->balloc       = 0;
  sqfp->nc           = 0;
  sqfp->linenumber   = 1;

  /* If we haven't determined an unaligned format by peeking, then
   * check if it's an MSA file.
   */
  if (sqfp->format == eslSQFILE_UNKNOWN)
    {
      if ((status = sqfile_to_buffer(sqfp, &bf)) != eslOK) goto ERROR;

      /* Pass <fmtd> to capture any non-standard format issues we need to know about...
       * nonstandard long phylip names, for example.
       *
       * esl_msafile uses ENOFORMAT for autodetection failure, not EFORMAT.
       * This is an inconsistency between esl_sqfile and esl_msafile that we'll fix someday.
       */
      status = esl_msafile_GuessFileFormat(bf, &(sqfp->format), &fmtd, sqfp->errbuf);
      if (status == eslOK)
        {
          if ((status = esl_msafile_OpenBuffer(/*byp_abc=*/NULL, bf, sqfp->format, &fmtd, &(sqfp->afp))) != eslOK) goto ERROR;
          sqfp->is_seekable = FALSE;
          ESL_DASSERT1(( sqfp->format == sqfp->afp->format ));
        }
      else if (status == eslENOFORMAT)
        {
          if ((status = sqfile_from_buffer(bf, sqfp)) != eslOK) goto ERROR;
        }
      else { esl_buffer_Close(bf); goto ERROR; }
    }

  sqfp->is_recording = FALSE;
  sqfp->mpos         = 0;
  return (sqfp->format == eslSQFILE_UNKNOWN) ? eslEFORMAT : eslOK;

 ERROR:
  sqfp->format       = eslSQFILE_UNKNOWN;
  sqfp->mpos         = 0;
  sqfp->is_recording = FALSE;
  sqfp->is_linebased = FALSE;
  if (sqfp->buf) { free(sqfp->buf); sqfp->buf = NULL; sqfp->balloc = 0; }
  return status;
}




/* sqfile_to_buffer()
 *
 * Used by sqfile_guess_format() as it switches to guessing (and
 * handling) MSA file formats.
 *
 * <esl_msafile_GuessFileFormat()> takes an ESL_BUFFER, so we create a
 * valid ESL_BUFFER by cannibalizing some of the internals of the
 * ESL_SQFILE, including the <sqfp->mem> buffer where the ESL_SQFILE
 * read the start of the input file, which we rewind to position 0. By
 * transferring this data to the ESL_BUFFER, we can guess MSA file
 * formats even if the input <sqfp->fp> is a nonrewindable stream.
 *
 * The <sqfp> is in an ethereal state after this. Do not use it while
 * the temporary <bf> is in use. sqfile_guess_format() will either
 * successfully detect an MSA format and convert the <sqfp>'s
 * internals to reading through <sqfp->afp>, or it will call
 * buffer_to_sqfile() to break down the <bf> and restore the internals
 * of <sqfp>.
 * 
 * Returns: <eslOK> on success, and internal mem buffer stuff from
 *          <sqfp> has been temporarily transferred to a new
 *          <*ret_bf> and rewound to position 0 in the input.
 *          
 * Throws:  <eslEMEM> on allocation failure.
 *          <*ret_bf> is NULL.
 */
static int
sqfile_to_buffer(ESL_SQFILE *sqfp, ESL_BUFFER **ret_bf)
{
  ESL_BUFFER *bf = NULL;
  int         status;

  if ((bf = esl_buffer_Create()) == NULL) { status = eslEMEM; goto ERROR; }

  /* ESL_BUFFER expects to have its first chunk of the input preloaded. */
  if (sqfp->mn == 0 && sqfp->mode != eslSQFILE_MEM)
    { if ((status = loadmem(sqfp)) != eslOK && status != eslEOF) goto ERROR; }

  /* Hand over the sqfp's internal mem buffer to the new ESL_BUFFER */
  bf->fp         = sqfp->fp;                  sqfp->fp     = NULL;
  bf->mem        = sqfp->mem;                 sqfp->mem    = NULL;
  bf->n          = (esl_pos_t) sqfp->mn;      sqfp->mn     = 0;
  bf->balloc     = (esl_pos_t) sqfp->allocm;  sqfp->allocm = 0;
  bf->pos        = 0;                         sqfp->mpos   = 0;   // rewind the buffer to the start, position 0
  bf->baseoffset = 0;                         sqfp->moff   = 0;   
  bf->pagesize   = eslSQFILE_READBUFSIZE;
  // filename, cmdline are NULL, errmsg[0] is '\0' already

  if (sqfp->mode == eslSQFILE_GZIP)
    { if ((status = esl_sprintf(&(bf->cmdline), "gzip -dc %s", sqfp->filename)) != eslOK) goto ERROR; }
  if (strcmp(sqfp->filename, "-") != 0)
    { if ((status = esl_strdup(sqfp->filename, -1, &(bf->filename)))            != eslOK) goto ERROR; }

  if      (sqfp->mode == eslSQFILE_FILE)       bf->mode_is = eslBUFFER_FILE;
  else if (sqfp->mode == eslSQFILE_STREAM)     bf->mode_is = eslBUFFER_STREAM;
  else if (sqfp->mode == eslSQFILE_GZIP)       bf->mode_is = eslBUFFER_CMDPIPE;
  else if (sqfp->mode == eslSQFILE_FILESTREAM) bf->mode_is = eslBUFFER_STREAM;
  else if (sqfp->mode == eslSQFILE_MEM)        bf->mode_is = eslBUFFER_STRING;

  *ret_bf = bf;
  return eslOK;

 ERROR:
  esl_buffer_Close(bf);
  *ret_bf = NULL;
  return status;
}

/* sqfile_from_buffer()
 *
 * Autodetection of MSA formats failed. Tear down the temporary
 * ESL_BUFFER <bf> and restore the internal input buffer state of
 * <sqfp>.
 *
 * <bf> is destroyed. <sqfp->mem> contains the start of the input, for
 * as much as the unaligned and then MSA format guessers read into it,
 * and we rewind to the start (sqfp->mpos = 0).
 *
 * Returns <eslOK> on success. <bf> is destroyed; <sqfp> is restored.
 *
 * Throws <eslEINVAL> if <sqfp> is in an unexpected state that can't
 * be restored from <bf>. <bf> is still destroyed; <sqfp> shouldn't be
 * used and should be closed by the caller.
 */
static int
sqfile_from_buffer(ESL_BUFFER *bf, ESL_SQFILE *sqfp)
{
  int status;

  if (bf->baseoffset != 0) ESL_XEXCEPTION(eslEINVAL, "<sqfp> in unexpected recording state");

  sqfp->fp     = bf->fp;          bf->fp         = NULL;
  sqfp->mem    = bf->mem;         bf->mem        = NULL;
  sqfp->mn     = bf->n;           bf->n          = 0;
  sqfp->allocm = bf->balloc;      bf->balloc     = 0;
  sqfp->mpos   = 0;               bf->pos        = 0;      // rewind to position 0
  sqfp->moff   = 0;               bf->baseoffset = 0;

  esl_buffer_Close(bf);
  return eslOK;

 ERROR:
  esl_buffer_Close(bf);
  return status;
}
/*------------------ end, opening an ESL_SQFILE ----------------------*/




/*****************************************************************
 * 2. Guessing the alphabet
 *****************************************************************/

/* Function:  esl_sqfile_GuessAlphabet()
 * Synopsis:  Guess the alphabet of an open <ESL_SQFILE>.
 *
 * Purpose:   After opening <sqfp>, attempt to guess what alphabet its
 *            sequences are in, by inspecting up to 4000 residues of
 *            the first sequence in the file, and return this alphabet
 *            type in <*ret_type>.
 *
 *            The limit of a 4000 residue window is so we don't go
 *            reading a whole 100M+ chromosome for this.
 *
 *            Because it only looks at the first sequence in the file,
 *            you can occasionally have a frustrating situation where
 *            the first sequence is some short ambiguous thing and the
 *            second sequence is obviously DNA or protein, and we'll
 *            still return <eslENOALPHABET>. Our programs allow
 *            callers to assert the alphabet with options like
 *            --dna|--rna|--amino so we don't spuriously fail for this
 *            reason on high-throughput work where the input files
 *            have known alphabets.
 *
 * Returns:   <eslOK> on success, and <*ret_type> is set to <eslDNA>,
 *            <eslRNA>, or <eslAMINO>.
 *            
 *            Returns <eslENOALPHABET> if the alphabet can't be
 *            reliably guessed.
 *            
 *            Returns <eslEFORMAT> if a parse error is encountered.
 *            Call <esl_sqfile_GetErrorBuf()> to get a ptr to a
 *            user-directed error message describing the problem,
 *            including the line number on which it was found.
 *            
 *            Returns <eslENODATA> if the file appears to be empty.
 *
 *            On any error, <*ret_type> is <eslUNKNOWN>.
 *
 * Throws:    <eslEMEM> on allocation error;
 *            <eslEINVAL> if <sqfp> is already in digital mode;
 *            <eslEINCONCEIVABLE> on unimaginable internal errors.
 */
int
esl_sqfile_GuessAlphabet(ESL_SQFILE *sqfp, int *ret_type)
{
  ESL_SQ *sq = NULL;
  int     status;

  /* Special case: for MSA files, hand this off to msafile_GuessAlphabet. */
  if (esl_sqfile_IsAlignment(sqfp->format)) return esl_msafile_GuessAlphabet(sqfp->afp, ret_type);

  /* set the sqfp to record; we'll rewind afterwards and use the recording */
  sqfp->is_recording = TRUE;

  if ((sq = esl_sq_Create()) == NULL) { status = eslEMEM; goto ERROR; }

  status = esl_sqfile_ReadWindow(sqfp, 0, 4000, sq);   // ReadWindow() so we don't read a whole 100M+ chromosome for this
  if      (status == eslEOF) { status = eslENODATA; goto ERROR; }
  else if ((status != eslOK) && (status != eslEOD)) goto ERROR;

  if ((status = esl_sq_GuessAlphabet(sq, ret_type)) != eslOK) goto ERROR;

  /* reset the sqfp, so subsequence reads will use the recording next */
  sqfp->mpos         = 0;
  sqfp->nc           = 0;   // so loadbuf() below doesn't count a line
  sqfp->linenumber   = 1;
  sqfp->is_recording = FALSE;
  if ((status = loadbuf(sqfp)) != eslOK) ESL_EXCEPTION(status, "buffer load failed, but shouldn't have"); // only affects line-oriented parser: reload buf from mem
  esl_sq_Destroy(sq);
  return eslOK;

 ERROR:
  esl_sq_Destroy(sq);
  *ret_type = eslUNKNOWN;
  return status; 
}
/*---------------- end, guessing the alphabet -------------------*/



/*****************************************************************
 * 3. Sequence reading (sequential)
 *****************************************************************/ 

/* Function:  esl_sqfile_Read()
 * Synopsis:  Read the next sequence from a file.
 *
 * Purpose:   Reads the next sequence from open sequence file <sqfp> into 
 *            <sq>. Caller provides an allocated and initialized <sq>, which
 *            will be internally reallocated if its space is insufficient.
 *
 * Returns:   <eslOK> on success; the new sequence is stored in <sq>.
 * 
 *            Returns <eslEOF> when there is no sequence left in the
 *            file (including first attempt to read an empty file).
 * 
 *            Returns <eslEFORMAT> if a parse error is encountered.
 *            Call <esl_sqfile_GetErrorBuf()> to get a ptr to a
 *            user-directed error message describing the problem,
 *            including the line number on which it was found.
 *
 * Throws:    <eslEMEM> on allocation failure;
 *            <eslEINVAL> if <sq> and <sqfp> differ in text/digital mode or alphabet type;
 *            <eslEINCONCEIVABLE> on internal error.
 */
int
esl_sqfile_Read(ESL_SQFILE *sqfp, ESL_SQ *sq)
{
  int status;

  if ((status = check_sq_mode(sqfp, sq)) != eslOK) return status;

  /* Side case: MSA file that we're getting unaligned sequences from
   */
  if (esl_sqfile_IsAlignment(sqfp->format))
    {
      ESL_SQ *tmpsq = NULL;
      if (sqfp->msa == NULL || sqfp->idx >= sqfp->msa->nseq)
        { // do we need to load a new alignment?
          esl_msa_Destroy(sqfp->msa);
          status = esl_msafile_Read(sqfp->afp, &(sqfp->msa));
          if (status == eslEFORMAT)
            { // oops, a parse error; upload the error info from afp to sqfp 
              sqfp->linenumber = sqfp->afp->linenumber;
              strcpy(sqfp->errbuf, sqfp->afp->errmsg); // errbufs must be same size 
              return eslEFORMAT;
            }
          if (status != eslOK) return status;
          sqfp->idx = 0;
        }
      
      /* grab next seq from alignment */
      /* this is inefficient; it goes via a temporarily allocated copy of the sequence */
      if ((status = esl_sq_FetchFromMSA(sqfp->msa, sqfp->idx, &tmpsq)) != eslOK) return status;
      esl_sq_GrowTo(sq, tmpsq->n);
      esl_sq_Copy(tmpsq, sq);
      esl_sq_Destroy(tmpsq);
      sqfp->idx++;

      sq->start = 1;
      sq->end   = sq->n;
      sq->C     = 0;
      sq->W     = sq->n;
      sq->L     = sq->n;
      return eslOK;
    }

  /* Main case: read next seq from sqfp's stream
   */
  if (sqfp->nc == 0) return eslEOF;
  if ((status = sqfp->parse_header(sqfp, sq)) != eslOK) return status; // EMEM, EOF, EFORMAT 
  return read_seq(sqfp, sq);                                           // EMEM, EFORMAT
}


/* Function:  esl_sqfile_ReadInfo()
 * Synopsis:  Read sequence info, but not the sequence itself.
 *
 * Purpose:   Read the next sequence from open sequence file <sqfp>,
 *            but don't store the sequence (or secondary structure).
 *            Upon successful return, <s> holds all the available 
 *            information about the sequence -- its name, accession,
 *            description, and overall length <sq->L>. 
 *            
 *            This is useful for indexing sequence files, where
 *            individual sequences might be ginormous, and we'd rather
 *            avoid reading complete seqs into memory.
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslEMEM> on allocation error.
 *            <eslEINVAL> if <sq> and <sqfp> differ in text/digital mode or alphabet type.
 */
int
esl_sqfile_ReadInfo(ESL_SQFILE *sqfp, ESL_SQ *sq)
{
  int64_t n;
  int     status;

  if ((status = check_sq_mode(sqfp, sq)) != eslOK) return status;

  if (esl_sqfile_IsAlignment(sqfp->format))
    {
      ESL_SQ *tmpsq = NULL;
      if (sqfp->msa == NULL || sqfp->idx >= sqfp->msa->nseq)
        { // do we need to load a new alignment?
          esl_msa_Destroy(sqfp->msa);
          status = esl_msafile_Read(sqfp->afp, &(sqfp->msa));
          if (status == eslEFORMAT)
            { // oops, a parse error; upload the error info from afp to sqfp 
              sqfp->linenumber = sqfp->afp->linenumber;
              strcpy(sqfp->errbuf, sqfp->afp->errmsg); // errbufs must be same size! 
              return eslEFORMAT;
            }
          if (status != eslOK) return status;
          sqfp->idx = 0;
        }
      
      /* grab next seq from alignment */
      /* this is inefficient; it goes via a temporarily allocated copy of the sequence */
      if ((status = esl_sq_FetchFromMSA(sqfp->msa, sqfp->idx, &tmpsq)) != eslOK) return status;
      if (tmpsq->dsq != NULL) tmpsq->dsq[1] = eslDSQ_SENTINEL;
      else                    tmpsq->seq[0] = '\0';
      esl_sq_Copy(tmpsq, sq);
      esl_sq_Destroy(tmpsq);
      sqfp->idx++;

      if (sq->dsq != NULL) sq->dsq[1] = eslDSQ_SENTINEL;
      else                 sq->seq[0] = '\0';
      if (sq->ss  != NULL) { free(sq->ss); sq->ss = NULL; }

      sq->n     = 0;
      sq->start = 0;
      sq->end   = 0;
      sq->C     = 0;
      sq->W     = 0;
      return eslOK;
    }

  if (sqfp->nc == 0) return eslEOF;
  if ((status = sqfp->parse_header(sqfp, sq)) != eslOK) return status; /* EOF, EFORMAT */

  sqfp->L       = 0;
  do {
    status = seebuf(sqfp, NULL, -1, &n);
    sqfp->L += n;
    sq->eoff = sqfp->boff + sqfp->bpos - 1;
    if (status == eslEFORMAT) return status;
    if (status == eslEOD)     break;
  } while ((status = loadbuf(sqfp)) == eslOK);
    
  if      (status == eslEOF) { if (! sqfp->eof_is_ok) ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "Unexpected EOF; file truncated?");  }
  else if (status == eslEOD) { if ((status = sqfp->parse_end(sqfp, sq)) != eslOK) return status; }
  else if (status != eslOK)  return status;
  sq->L = sqfp->L;

  /* Set coord system for an info-only ESL_SQ  */
  if (sq->dsq != NULL) sq->dsq[1] = eslDSQ_SENTINEL;
  else                 sq->seq[0] = '\0';
  if (sq->ss  != NULL) { free(sq->ss); sq->ss = NULL; }
  sq->n     = 0;
  sq->start = 0;
  sq->end   = 0;
  sq->C     = 0;
  sq->W     = 0;
  return eslOK;
}



/* Function:  esl_sqfile_ReadWindow()
 * Synopsis:  Read next window of sequence.
 *
 * Purpose:   Read a next window of <W> residues from open file <sqfp>,
 *            keeping <C> residues from the previous window as
 *            context, and keeping previous annotation in the <sq>
 *            as before. 
 *            
 *            If this is the first window of a new sequence record,
 *            <C> is ignored (there's no previous context yet), and
 *            the annotation fields of the <sq> (name, accession, and
 *            description) are initialized by reading the sequence
 *            record's header. This is the only time the annotation
 *            fields are initialized.
 *            
 *            On return, <sq->dsq[]> contains the window and its
 *            context; residues <1..sq->C> are the previous context,
 *            and residues <sq->C+1..sq->n> are the new window.  The
 *            start and end coordinates of the whole <dsq[1..n]>
 *            (including context) in the original source sequence are
 *            <sq->start..sq->end>. (Or, for text mode sequences,
 *            <sq->seq[0..sq->C-1,sq->C..sq->n-1]>, while <start> and
 *            <end> coords are still <1..L>.)
 *
 *            When a sequence record is completed and no more data
 *            remain, <eslEOD> is returned, with an ``info'' <sq>
 *            structure (containing the annotation and the total
 *            sequence length <L>, but no sequence). (The total
 *            sequence length <L> is unknown in <sq> until this
 *            <eslEOD> return.)
 *            
 *            The caller may then do one of two things before calling
 *            <esl_sq_ReadWindow()> again; it can reset the sequence
 *            with <esl_sq_Reuse()> to continue reading the next
 *            sequence in the file, or it can set a negative <W> as a
 *            signal to read windows from the reverse complement
 *            (Crick) strand. Reverse complement reading only works
 *            for nucleic acid sequence. 
 *            
 *            If you read the reverse complement strand, you must read
 *            the whole thing, calling <esl_sqfile_ReadWindow()> with
 *            negative <W> windows until <eslEOD> is returned again
 *            with an empty (info-only) <sq> structure. When that
 *            <EOD> is reached, the <sqfp> is repositioned at the
 *            start of the next sequence record; the caller should now
 *            <Reuse()> the <sq>, and the next <esl_sqfile_ReadWindow()>
 *            call must have a positive <W>, corresponding to starting
 *            to read the Watson strand of the next sequence.
 *
 *            Note that the <ReadWindow()> interface is designed for
 *            an idiom of sequential reading of complete sequences in
 *            overlapping windows, possibly on both strands; if you
 *            want more freedom to move around in the sequence
 *            grabbing windows in another order, you can use the
 *            <FetchSubseq()> interface.
 *
 *            Reading the reverse complement strand requires file
 *            repositioning, so it will not work on non-repositionable
 *            streams like gzipped files or a stdin pipe. Moreover,
 *            for reverse complement input to be efficient, the
 *            sequence file should have consistent line lengths, 
 *            suitable for SSI's fast subsequence indexing.
 *            
 * Returns:   <eslOK> on success; <sq> now contains next window of
 *            sequence, with at least 1 new residue. The number
 *            of new residues is <sq->W>; <sq->C> residues are 
 *            saved from the previous window. Caller may now
 *            process residues <sq->dsq[sq->C+1]..sq->dsq[sq->n]>.
 *            
 *            <eslEOD> if no new residues were read for this sequence
 *            and strand, and <sq> now contains an empty info-only
 *            structure (annotation and <L> are valid). Before calling
 *            <esl_sqfile_ReadWindow()> again, caller will either want
 *            to make <W> negative (to start reading the Crick strand
 *            of the current sequence), or it will want to reset the
 *            <sq> (with <esl_sq_Reuse()>) to go on the next sequence.
 *            
 *            <eslEOF> if we've already returned <eslEOD> before to
 *            signal the end of the previous seq record, and moreover,
 *            there's no more sequence records in the file.
 *            
 *            <eslEINVAL> if an invalid residue is found in the
 *            sequence, or if you attempt to take the reverse
 *            complement of a sequence that can't be reverse
 *            complemented.
 *
 * Throws:    <eslESYNTAX> if you try to read a reverse window before
 *            you've read forward strand.
 *            
 *            <eslECORRUPT> if something goes awry internally in the
 *            coordinate system.
 *            
 *            <eslEINVAL> if <sq> and <sqfp> differ in text/digital
 *            mode or alphabet type.
 *
 *            <eslEMEM> on allocation error.
 *
 * Notes:     Reading the reverse complement with a negative W is very
 *            inefficient. nhmmer doesn't even use it; instead, it
 *            reverse complements each sequence window as it does a
 *            single forward pass. Don't use the -W method if you can
 *            avoid it; favor nhmmer's approach instead.
 *
 *            The reverse pass is especially inefficient on files with
 *            variable line lengths, where bpl/rpl aren't set. This
 *            could be improved by checkpointing the sequence position
 *            and disk offset for each forward window.
 */
int
esl_sqfile_ReadWindow(ESL_SQFILE *sqfp, int C, int W, ESL_SQ *sq)
{
  ESL_SQ *tmpsq = NULL;
  int     actual_start;
  int64_t nres;
  int64_t line;
  off_t   offset;
  int     status;

  if ((status = check_sq_mode(sqfp, sq)) != eslOK) return status;

  if (esl_sqfile_IsAlignment(sqfp->format))
    {
      // special: if we're initializing a revcomp window read, back sqfp->idx up one
      if (W < 0 && sq->start == 0) sqfp->idx--;

      if (sqfp->msa == NULL || sqfp->idx >= sqfp->msa->nseq)
        { // need new alignment? 
          esl_msa_Destroy(sqfp->msa);
          status = esl_msafile_Read(sqfp->afp, &(sqfp->msa));
          if (status == eslEFORMAT)
            { // oops, a parse error; upload the error info from afp to sqfp 
              sqfp->linenumber = sqfp->afp->linenumber;
              strcpy(sqfp->errbuf, sqfp->afp->errmsg); // errbufs must be same size
              return eslEFORMAT;
            }
          else if (status != eslOK) goto ERROR;
          sqfp->idx = 0;
        }
      
      /* grab appropriate seq from alignment into tmpsq */
      if ((status = esl_sq_FetchFromMSA(sqfp->msa, sqfp->idx, &tmpsq)) != eslOK) goto ERROR;

      /* by default, tmpsq is text-mode, convert it to digital if that's what sq is*/
      if (sq->seq == NULL &&
          (( status = esl_sq_Digitize(sq->abc, tmpsq)) != eslOK)) 
        goto ERROR;

    /* Figure out tmpsq coords we'll put in sq */
    if (W > 0)
      { /* forward strand */
        sq->C     = ESL_MIN(sq->n, C);
        sq->start = sq->end - sq->C + 1;
        sq->end   = ESL_MIN(tmpsq->L, sq->end + W);
        sq->n     = sq->end - sq->start + 1;
        sq->W     = sq->n - sq->C;
      }
    else
      { /* reverse strand */
        if (sq->L == -1) ESL_XEXCEPTION(eslESYNTAX, "Can't read reverse complement until you've read forward strand");

        sq->C     = ESL_MIN(sq->n, sq->end + C - 1);
        sq->end   = (sq->start == 0 ? sq->L : sq->end + sq->C - 1);
        sq->start = ESL_MAX(1, sq->end + W - sq->C - 1);
        sq->n     = sq->end - sq->start + 1;
        sq->W     = sq->n - sq->C;
      }

    if (sq->W == 0) /* no new sequence? that's the EOD case */
      {
        sq->start = 0;
        sq->end   = 0;
        sq->C     = 0;
        sq->W     = 0;
        sq->n     = 0;
        sq->L     = tmpsq->L;
        if      (sq->dsq) sq->dsq[1] = eslDSQ_SENTINEL;
        else if (sq->seq) sq->seq[0] = '\0';

        sqfp->idx++;
        esl_sq_Destroy(tmpsq);
        return eslEOD;
      }

    /* Copy the sequence frag.  */
    if (tmpsq->ss != NULL && sq->ss == NULL) ESL_ALLOC(sq->ss, sizeof(char) * (sq->salloc)); /* this *must* be for salloc  */
    esl_sq_GrowTo(sq, sq->n);
    if (tmpsq->seq != NULL)
      { /* text mode */
        memcpy(sq->seq, tmpsq->seq + sq->start - 1, sizeof(char) * sq->n);
        sq->seq[sq->n] = '\0';
        if (tmpsq->ss != NULL) {
          memcpy(sq->ss, tmpsq->ss + sq->start - 1, sizeof(char) * sq->n);
          sq->ss[sq->n] = '\0';
        }
      }
    else
      {
        memcpy(sq->dsq + 1, tmpsq->dsq + sq->start, sizeof(ESL_DSQ) * sq->n);
        sq->dsq[sq->n+1] = eslDSQ_SENTINEL;
        if (tmpsq->ss != NULL) {
          memcpy(sq->ss + 1, tmpsq->ss + sq->start, sizeof(char) * sq->n);
          sq->ss[sq->n+1] = '\0';
        }
      }
    if (W < 0 && esl_sq_ReverseComplement(sq) != eslOK)
      ESL_XFAIL(eslEINVAL, sqfp->errbuf, "Can't reverse complement that sequence window");

    /* Copy annotation */
    if ((status = esl_sq_SetName     (sq, tmpsq->name))   != eslOK) goto ERROR;
    if ((status = esl_sq_SetSource   (sq, tmpsq->name))   != eslOK) goto ERROR;
    if ((status = esl_sq_SetAccession(sq, tmpsq->acc))    != eslOK) goto ERROR;
    if ((status = esl_sq_SetDesc     (sq, tmpsq->desc))   != eslOK) goto ERROR;
    sq->roff = -1;
    sq->doff = -1;
    sq->eoff = -1;
    sq->hoff = -1;

    esl_sq_Destroy(tmpsq);
    return eslOK;
  }

  /* Now for the normal case: we're reading a normal unaligned seq file, not an alignment. */
  /* Negative W indicates reverse complement direction */
  if (W < 0)
  {
    if (sq->L == -1) ESL_EXCEPTION(eslESYNTAX, "Can't read reverse complement until you've read forward strand");

    if (sq->end == 1 || sq->L == 0)
      { /* last end == 1 means last window was the final one on reverse strand,
         * so we're EOD; jump back to last forward position.
         *
         * Also check for the unusual case of sq->L == 0, a completely empty sequence:
         * in that case, immediately return eslEOD.
         */
        if (sqfp->bookmark_offset > 0) 
          {
            if (esl_sqfile_Position(sqfp, sqfp->bookmark_offset) != eslOK)
              ESL_EXCEPTION(eslECORRUPT, "Failed to reposition seq file at last forward bookmark");
            sqfp->linenumber = sqfp->bookmark_linenum;
          } 
        else 
          sqfp->nc = 0; /* signals EOF */

        sqfp->bookmark_offset  = 0;
        sqfp->bookmark_linenum = 0;

        sq->start      = 0;
        sq->end        = 0;
        sq->C          = 0;
        sq->W          = 0;
        sq->n          = 0;
        /* sq->L stays as it is */
        if (sq->dsq != NULL) sq->dsq[1] = eslDSQ_SENTINEL;
        else                 sq->seq[0] = '\0';
        return eslEOD;
      }

    /* If sq->start == 0, we haven't read any reverse windows yet;
     * init reading from sq->L
     */
    W = -W;
    if (sq->start == 0)
      {
        sq->start        = ESL_MAX(1, (sq->L - W + 1));
        sq->end          = sq->L;
        sq->C            = 0;
        sq->W            = sq->end - sq->start + 1;
        sqfp->curbpl     = -1;
        sqfp->currpl     = -1;
        sqfp->prvbpl     = -1;
        sqfp->prvrpl     = -1;
        sqfp->linenumber = -1;
        sqfp->L          = -1;
      }
    else
      { /* Else, we're continuing to next window; prv was <end>..<start> */
        sq->C     = ESL_MIN(C, sq->L - sq->end + 1);    /* based on prev window's end */
        sq->end   = sq->end + sq->C - 1;                /* also based on prev end     */
        sq->start = ESL_MAX(1, (sq->end - W - sq->C + 1));
        sq->W     = sq->end - sq->start + 1 - sq->C;
      }

    /* Now position for a subseq fetch of <start..end> on fwd strand, using SSI offset calc  */
    ESL_DASSERT1(( sq->doff != 0 ));
    if (sqfp->bpl <= 0 || sqfp->rpl <= 0)      /* no help; brute force resolution. */
      {
        offset       = sq->doff;
        actual_start = 1;
      }
    else if (sqfp->bpl == sqfp->rpl+1)         /* residue resolution */
      {
        line = (sq->start-1) / sqfp->rpl; /* data line #0.. that <end> is on */
        offset       = sq->doff + line * sqfp->bpl + (sq->start-1)%sqfp->rpl;
        actual_start = sq->start;
      }
    else /* line resolution */
      {
        line         = (sq->start-1) / sqfp->rpl; /* data line #0.. that <end> is on */
        offset       = sq->doff + line * sqfp->bpl;
        actual_start = 1 + line * sqfp->rpl;
      }

    if (esl_sqfile_Position(sqfp, offset) != eslOK)
      ESL_EXCEPTION(eslECORRUPT, "Failed to reposition seq file for reverse window read");

    /* grab the subseq and rev comp it */
    if ((status = esl_sq_GrowTo(sq, sq->C+sq->W)) != eslOK) return status;
    sq->n = 0;
    status = read_nres(sqfp, sq, (sq->start - actual_start), (sq->end - sq->start + 1), &nres);

    if (status != eslOK || nres < (sq->end - sq->start + 1))
      ESL_EXCEPTION(eslECORRUPT, "Failed to extract %d..%d", sq->start, sq->end);

    status = esl_sq_ReverseComplement(sq);
    if      (status    == eslEINVAL) ESL_FAIL(eslEINVAL, sqfp->errbuf, "can't reverse complement that seq - it's not DNA/RNA");
    else if (status    != eslOK)     return status;

    return eslOK;
  }

  /* Else, we're reading the forward strand */
  else
  { /* sq->start == 0 means we haven't read any windows on this sequence yet...
     * it's a new record, and we need to initialize with the header and
     * the first window. This is the only case that we're allowed to return
     * EOF from.
     */
    if (sq->start == 0)
      {
        if (sqfp->nc == 0) return eslEOF;
        if ((status = sqfp->parse_header(sqfp, sq)) != eslOK) return status; /* EOF, EFORMAT */
        sq->start     = 1;
        sq->C         = 0;  // no context in first window
        sq->L         = -1; // won't be known 'til EOD.
        sqfp->L       = 0;  // init to 0, so we can count residues as we go
        esl_sq_SetSource(sq, sq->name);
        /* the <sqfp->buf> is now positioned at the start of seq data */
        /* sqfp->linenumber is ok where it is */
        /* the header_*() routines initialized rpl,bpl bookkeeping at start of seq line,
         * and also sq->doff,roff.
         */
      }
    else
      { /* else we're reading a window other than first; slide context over. */
        sq->C = ESL_MIN(C, sq->n);

        /* if the case where the window is smaller than the context and the
         * context is not full, it is not necessary to move the context part
         * of the sequence that has been read in.
         */
        if (sq->C >= C) {
          /* now handle the case where the context is full */
          if (sq->seq != NULL) memmove(sq->seq,   sq->seq + sq->n - sq->C,     sq->C);
          else                 memmove(sq->dsq+1, sq->dsq + sq->n - sq->C + 1, sq->C);
          sq->start = sqfp->L - sq->C + 1;
          sq->n = C;
        }
      }

    if ((status = esl_sq_GrowTo(sq, C+W)) != eslOK) return status; // EMEM
    status = read_nres(sqfp, sq, 0, W, &nres);
    sqfp->L += nres;

    if (status == eslEOD)
      { // Forward strand is done. 0 residues were read. Return eslEOD and an empty (info) <sq>.
        if ((status = sqfp->parse_end(sqfp, sq)) != eslOK) return status;
        sq->start      = 0;
        sq->end        = 0;
        sq->C          = 0;
        sq->W          = 0;
        sq->L          = sqfp->L;
        sq->n          = 0;

        if (sqfp->nc > 0) {
          sqfp->bookmark_offset  = sqfp->boff+sqfp->bpos; // remember where the next seq starts
          sqfp->bookmark_linenum = sqfp->linenumber;      //   ... and what line it's on
        } else {
          sqfp->bookmark_offset  = 0;                     // signals for EOF, no more seqs
          sqfp->bookmark_linenum = 0;
        }

        if (sq->dsq != NULL) sq->dsq[1] = eslDSQ_SENTINEL; // erase the saved context 
        else                 sq->seq[0] = '\0';
        return eslEOD;
      }
    else if (status == eslOK)
      { // Forward strand is still in progress. <= W residues were read. Return eslOK.
        sq->end        = sq->start + sq->C + nres - 1;
        sq->W          = nres;
        return eslOK;
      }
    else return status; // EFORMAT,EMEM
  }
  /*NOTREACHED*/
  return eslOK;

 ERROR:
  if (tmpsq) esl_sq_Destroy(tmpsq);
  return status;
}

/* Function:  esl_sqfile_ReadBlock()
 * Synopsis:  Read the next block of sequences from a file.
 *
 * Purpose:   Reads a block of sequences from open sequence file <sqfp> into 
 *            <sqBlock>.
 *            
 *            If <long_target> is FALSE, the sequences are expected to
 *            be protein: individual sequences won't be long, so we
 *            can read complete sequences. If <max_sequences> is > 0,
 *            read <max_sequences> sequences, up to at most
 *            eslSQFILE_BLOCK_MAXRES residues. <max_init_window> is
 *            irrelevant if <long_target> is false.
 *
 *            If <long_target> is TRUE, the sequences are expected to
 *            be DNA.  Because individual DNA sequences can exceed
 *            eslSQFILE_BLOCK_MAXRES, we use ReadWindow() to read
 *            chunks of sequence no larger than <max_residues>, and
 *            must allow for the possibility that a request will be
 *            made to continue reading a partly-read sequence. This
 *            case also respects the <max_sequences> limit.
 * 
 *            If <long_target> is true and <max_init_window> is TRUE,
 *            the first window read from each sequence (of length L)
 *            is always min(L, <max_residues>). If <max_init_window>
 *            is FALSE, then the length of the first window read from
 *            each sequence is calculated differently as
 *            max(<max_residues> - <size>, <max_residues> * .05);
 *            where <size> is total number of residues already
 *            existing in the block. <max_init_window> == TRUE mode
 *            was added to ensure that the window boundaries read are
 *            not dependent on the order of the sequence in the file,
 *            thus ensuring reproducibility if (for example) a user
 *            extracts one sequence from a file and reruns a program
 *            on it (and all else remains equal).
 *
 * Returns:   <eslOK> on success; the new sequence is stored in <sqBlock>.
 * 
 *            Returns <eslEOF> when there is no sequence left in the
 *            file (including first attempt to read an empty file).
 * 
 *            Returns <eslEFORMAT> if a parse error is encountered.
 *            Call <esl_sqfile_GetErrorBuf()> to get a ptr to a
 *            user-directed error message describing the problem,
 *            including the line number on which it was found.
 *
 * Throws:    <eslEMEM> on allocation failure;
 *            <eslEINVAL> if <sqBlock> seqs and <sqfp> differ in
 *                 text/digital mode or alphabet type;
 *            <eslEINCONCEIVABLE> on internal error.
 */
int
esl_sqfile_ReadBlock(ESL_SQFILE *sqfp, ESL_SQ_BLOCK *sqBlock, int max_residues, int max_sequences, int max_init_window, int long_target)
{
  ESL_SQ *tmpsq  = NULL;
  int     i      = 0;
  int     size   = 0;
  int     status = eslOK;

  sqBlock->count = 0;
  if (max_sequences < 1 || max_sequences > sqBlock->listSize)
    max_sequences = sqBlock->listSize;

  if (!long_target)
    {  /* in these cases, an individual sequence won't ever be really long,
          so just read in a sequence at a time  */
      for (i = 0; i < max_sequences && size < eslSQFILE_BLOCK_MAXRES; ++i)
        {
          status = esl_sqfile_Read(sqfp, sqBlock->list + i);
          if (status != eslOK) break;
          size += sqBlock->list[i].n;
          ++sqBlock->count;
        }
    }
  else
    { /* DNA, not an alignment.  Might be really long sequences */

      if (max_residues < 1)
        max_residues = eslSQFILE_BLOCK_MAXRES;

      tmpsq = esl_sq_CreateDigital(sqBlock->list->abc);
      // if complete flag is set to FALSE, then the prior block must have ended with a window that was a possibly
      // incomplete part of it's full sequence. Read another overlapping window.
      if (! sqBlock->complete )
        {
          //overloading C as indicator of how big C should be for this window reading action
          status = esl_sqfile_ReadWindow(sqfp, sqBlock->list->C, max_residues, sqBlock->list);
          if (status == eslOK)
            {
              sqBlock->count = i = 1;
              size = sqBlock->list->n - sqBlock->list->C;
              sqBlock->list->L = sqfp->L;
              if (size == max_residues)
                { // Filled the block with a single very long window.
                  sqBlock->complete = FALSE; // default value, unless overridden below
                  status = skip_whitespace(sqfp);
                  if      (status == eslEOD) { // the sequence ended exactly here: parse the end of its record, as a serial read would
                    sqBlock->complete = TRUE;
                    status = burn_window_eod(sqfp, tmpsq, sqBlock->list->start, max_residues);
                  }
                  else if (status == eslEOF) { // end of file was reached before the next character was seen
                    sqBlock->complete = TRUE;
                    status = eslOK;
                  }
                  if (tmpsq) esl_sq_Destroy(tmpsq);
                  return status;
                }
              else
                {
                  // Burn off EOD (see notes for similar entry ~25 lines below), then go fetch the next sequence
                  if ((status = burn_window_eod(sqfp, tmpsq, sqBlock->list->start, max_residues)) != eslOK) {
                    if (tmpsq != NULL) esl_sq_Destroy(tmpsq);
                    return status;
                  }
                }
            }
          else if (status == eslEOD)
            { // turns out there isn't any more of the sequence to read, after all
            }
          else
            {
              if(tmpsq) esl_sq_Destroy(tmpsq);
              return status;
            }
        } // otherwise, just start at the beginning


      for (  ; i < max_sequences && size < max_residues; ++i)
        {
          /* restricted request_size is used to ensure that all blocks are pretty close to the
           * same size. Without it, we may either naively keep asking for max_residue windows,
           * which can result in a window with ~2*max_residues ... or we can end up with absurdly
           * short fragments at the end of blocks
           */
          int request_size = (max_init_window) ? max_residues : ESL_MAX(max_residues-size, max_residues * .05);

          esl_sq_Reuse(tmpsq);
          esl_sq_Reuse(sqBlock->list + i);

          status = esl_sqfile_ReadWindow(sqfp, 0, request_size, tmpsq); 
          esl_sq_Copy(tmpsq, sqBlock->list +i);
          if (status != eslOK && status != eslEOD) break; /* end of sequences (eslEOF), or we read an empty seq (eslEOD) or error (other)  */

          size += sqBlock->list[i].n - sqBlock->list[i].C;
          sqBlock->list[i].L = sqfp->L;
          ++(sqBlock->count);

          if (size >= max_residues)
            {
              // a full window worth of sequence has been read; did we reach the end of the final sequence in the block?
              sqBlock->complete = FALSE; // default value, unless overridden below
              status = skip_whitespace(sqfp);
              if      (status == eslEOD) { // the sequence ended exactly here: parse the end of its record, as a serial read would
                sqBlock->complete = TRUE;
                status = burn_window_eod(sqfp, tmpsq, sqBlock->list[i].start, max_residues);
              }
              else if (status == eslEOF) { // end of file was reached before the next character was seen
                sqBlock->complete = TRUE;
                status = eslOK;
              }

              if(tmpsq != NULL) esl_sq_Destroy(tmpsq);
              return status;
            }
          else if (status == eslEOD)
            {
              /* We've read an empty sequence of length 0, rare, but
               * possible, and we need to be able to handle it
               * gracefully. Ensure L is 0, set status to eslOK and move
               * on, we've already incremented sqBlock->count by 1
               * above. This means our block may contain zero-length
               * sequences when we return (that is, we still add these
               * seqs onto the block instead of skipping them altogether).
               */
              sqBlock->list[i].L = 0; /* actually, this should already be 0... */
              status = eslOK;
            }
          else {
            /* Sequence finished, but haven't yet reached max_residues. Need to burn off the EOD value
             * that will be returned by the next ReadWindow call. Can just use a tmp sq, after setting
             *  a couple values ReadWindow needs to see for correct processing.
             */
            if ((status = burn_window_eod(sqfp, tmpsq, sqBlock->list[i].start, max_residues)) != eslOK) {
              if (tmpsq) esl_sq_Destroy(tmpsq);
              return status;
            }
          }
        }
    }
  
  /* EOF will be returned only in the case were no sequences were read */
  if (status == eslEOF && i > 0) status = eslOK;
  sqBlock->complete = TRUE;
  if (tmpsq) esl_sq_Destroy(tmpsq);
  return status;
}

/* Function:  esl_sqfile_Parse()
 * Synopsis:  Parse an unaligned sequence from memory, not a file.
 *
 * Purpose:   Parse the buffer <buf> for one unaligned sequence <s> of type
 *            <format>.  The buffer must contain the entire sequence.
 *            The sequence is parsed in text or digital mode, matching
 *            the mode of <sq>.
 *
 * Returns:   <eslOK> on success.
 *            <eslEOF> if <buf> is empty.
 *            <eslEFORMAT> if <buf> can't be parsed in this <format>.
 *
 * Throws:    <eslEMEM>    on allocation error.
 *            <eslEINVAL>  on unsupported format.
 */
int
esl_sqfile_Parse(char *buf, int size, ESL_SQ *sq, int format)
{
  ESL_SQFILE     sqfp;
  const ESL_DSQ *abc_inmap = (sq->dsq ? sq->abc->inmap : NULL);
  int            status;

  /* fill in a dummy esl_sqfile structure used to parse buf */
  sqfile_init(&sqfp);
  sqfp.mem          = buf;
  sqfp.mn           = size;
  sqfp.mode         = eslSQFILE_MEM;
  sqfp.is_seekable  = FALSE;           // would be easy to seek, but we don't need to support it
  if (sq->dsq) {                       // parse in the same text/digital mode as <sq>
    sqfp.do_digital = TRUE;
    sqfp.abc        = sq->abc;
  }
  if ((status = esl_strdup("[]", -1, &(sqfp.filename))) != eslOK) goto ERROR;  // filename has to be something non-NULL for callers writing diagnostics

  /* Configure the <sqfp>'s parser and inmaps for this format. */
  switch (format) {
  case eslSQFILE_EMBL:     
    config_embl(&sqfp);    
    inmap_embl(&sqfp, abc_inmap);
    break;
  case eslSQFILE_UNIPROT:
    config_uniprot(&sqfp);
    inmap_embl(&sqfp, abc_inmap);  // UniProtKB formats share inmap_embl()
    break;
  case eslSQFILE_GENBANK:  
  case eslSQFILE_DDBJ:     
    config_genbank(&sqfp); 
    inmap_genbank(&sqfp, abc_inmap);
    break;
  case eslSQFILE_FASTA:    
    config_fasta(&sqfp);   
    inmap_fasta(&sqfp, abc_inmap);
    break;
  case eslSQFILE_DAEMON:    
    config_daemon(&sqfp);   
    inmap_daemon(&sqfp, abc_inmap);
    break;
  default:
    ESL_XEXCEPTION(eslEINVAL, "can't parse that format");
  }

  /* Preload the first line (line-based EMBL, GenBank parsers) or the
   * whole buffer (FASTA, daemon), as sqfile_configure() does when
   * reading a file. The EMBL and GenBank header parsers expect this.
   */
  if ((status = loadbuf(&sqfp)) != eslOK) goto ERROR;   /* eslEOF: <buf> is empty */

  /* Main case: read next seq from sqfp's stream */
  if ((status = sqfp.parse_header(&sqfp, sq)) != eslOK) goto ERROR; /* EOF, EFORMAT */
  if ((status = read_seq(&sqfp, sq))          != eslOK) goto ERROR; /* EMEM, EFORMAT */

  if (sqfp.balloc > 0) free(sqfp.buf);
  free(sqfp.filename);
  return eslOK;

 ERROR:
  free(sqfp.filename);
  if (sqfp.balloc > 0) free(sqfp.buf); // clang static analyzer can report a false positive leak here; 
  return status;                       // it can't see that we only allocated sqfp.buf if balloc > 0
}
/*--------------- end, sequence reading (sequential) ------------*/


/*****************************************************************
 * 4.  Sequence reading (sequential/parallel)
 *****************************************************************/

/* Function:  esl_sqfile_CreateChunk()
 * Synopsis:  Create a new, empty <ESL_SQFILE_CHUNK>.
 *
 * Purpose:   Create a new, empty chunk for raw sequence file
 *            input. 
 *
 * Returns:   ptr to the new chunk.
 *
 * Throws:    <NULL> on allocation failure.
 */
ESL_SQFILE_CHUNK *
esl_sqfile_CreateChunk(void)
{
  ESL_SQFILE_CHUNK *chu = NULL;
  int               status;

  ESL_ALLOC(chu, sizeof(ESL_SQFILE_CHUNK));
  chu->mem        = NULL;
  chu->n          = 0;
  chu->nalloc     = 0;
  chu->offset     = 0;
  chu->linenumber = -1;
  return chu;

 ERROR:
  return NULL;
}

/* Function:  esl_sqfile_DestroyChunk()
 * Synopsis:  Free an <ESL_SQFILE_CHUNK>.
 */
void
esl_sqfile_DestroyChunk(ESL_SQFILE_CHUNK *chu)
{
  if (chu) {
    free(chu->mem);
    free(chu);
  }
}


/* Function:  esl_sqfile_IsChunkable()
 * Synopsis:  Return TRUE if <sqfp> can be read in chunks.
 *
 * Purpose:   Return <TRUE> if open sequence file <sqfp> can be read
 *            with <esl_sqfile_ReadChunk()>; else <FALSE>.
 *
 *            Unaligned formats with an unambiguous line that starts
 *            each record can be read in chunks: FASTA, hmmpgmd,
 *            EMBL, UniProt, GenBank, and DDBJ. Daemon format and
 *            alignment formats can't. Neither can a chunk parser
 *            itself (or any other in-memory <ESL_SQFILE>).
 */
int
esl_sqfile_IsChunkable(const ESL_SQFILE *sqfp)
{
  return (sqfp->recstart != NULL && sqfp->mode != eslSQFILE_MEM ? TRUE : FALSE);
}


/* Function:  esl_sqfile_ReadChunk()
 * Synopsis:  Read a chunk of raw input, ending at a record start.
 *
 * Purpose:   Read the next chunk of raw input from open sequence file
 *            <sqfp> into <chu>, for parsing separately.  This lets a
 *            program parallelize input parsing.  A worker thread asks
 *            the reader ESL_SQFILE to fill its chunk with raw input,
 *            hands it to a specialized "chunk parser" ESL_SQFILE with
 *            <esl_sqfile_SetChunk()>, and then <esl_sqfile_Read()>
 *            calls to the chunk parser return parsed <ESL_SQ>
 *            individual sequences.
 *
 *            The chunk is at least <nbytes> long, unless the
 *            remaining input (to EOF) is shorter. The chunk ends at
 *            the first record start at or after its <nbytes>'th byte,
 *            or at EOF. Therefore a chunk contains exactly one or
 *            more complete records. A record longer than <nbytes> may
 *            results in reallocation to make the chunk longer.
 *
 *            A record start is an unambiguous line prefix that
 *            identifies a new record in this format: <>> in FASTA
 *            format, <ID > in UniProt and EMBL, <LOCUS > in GenBank
 *            and DDBJ. 
 *
 *            The first chunk includes anything that precedes the
 *            first record, such as blank lines, FASTA <;> comment
 *            lines, or a GenBank file header; the parser skips them.
 *
 *            Reading resumes where <sqfp> is: at the start of the
 *            input after <esl_sqfile_Open()> or
 *            <esl_sqfile_Position()>, or at the next record after
 *            <esl_sqfile_Read()>. Afterwards, <sqfp> is positioned at
 *            the record that starts the next chunk, so
 *            <esl_sqfile_ReadChunk()>, <esl_sqfile_Read()>, and
 *            <esl_sqfile_Position()> calls can be mixed.
 *
 *            <chu->offset> is the input offset of the first byte of
 *            the chunk. <chu->linenumber> is the line number of the
 *            first byte if it's known: in the first chunk after an
 *            open or a rewind, or after <esl_sqfile_Read()>
 *            calls. Otherwise it's -1, because <esl_sqfile_ReadChunk()>
 *            doesn't count lines. Parse error messages from a chunk
 *            end with " at line: <n>" when the line number is
 *            known, and " at byte offset: <n>" (the 0-based input
 *            offset) when it isn't.
 *
 *            Works for stdin, pipes, and <.gz> files, as well as
 *            files.
 *
 * Args:      sqfp   - open sequence file to read from
 *            nbytes - minimum chunk size, in bytes; >= 1
 *            chu    - chunk to read into; previous contents are overwritten
 *
 * Returns:   <eslOK> on success; <chu> holds one or more complete
 *            records, in <chu->mem[0..n-1]>.
 *
 *            <eslEOF> if there's no more input; <chu->n> is 0.
 *
 * Throws:    <eslEINVAL> if <sqfp> can't be read in chunks (see
 *            <esl_sqfile_IsChunkable()>; that includes a chunk
 *            parser itself), or if <nbytes> < 1.
 *            <eslEMEM> on allocation failure.
 *            <eslESYS> if an <fread()> fails.
 */
int
esl_sqfile_ReadChunk(ESL_SQFILE *sqfp, int64_t nbytes, ESL_SQFILE_CHUNK *chu)
{
  int64_t plen;            // length of the record start prefix, <sqfp->recstart>
  int64_t j;               // where to resume scanning <chu->mem> for a \n that might precede a record start
  int64_t cut    = -1;     // where the chunk ends: the first record start at or after <nbytes>; -1 until found
  int64_t ncarry;          // number of bytes past <cut>; they go back into <sqfp> as the start of its next input
  int64_t want;            // number of bytes to fread() next
  size_t  nread;
  char   *nlp;
  int     is_eof = FALSE;
  int     status;

  if (sqfp->recstart == NULL)      ESL_EXCEPTION(eslEINVAL, "esl_sqfile_ReadChunk(): this input format can't be read in chunks");
  if (sqfp->mode == eslSQFILE_MEM) ESL_EXCEPTION(eslEINVAL, "esl_sqfile_ReadChunk(): can't read chunks from a memory buffer or chunk parser");
  if (nbytes < 1)                  ESL_EXCEPTION(eslEINVAL, "esl_sqfile_ReadChunk(): <nbytes> must be >= 1");
  plen = strlen(sqfp->recstart);

  chu->n          = 0;
  chu->offset     = sqfp->boff + sqfp->bpos;
  chu->linenumber = sqfp->linenumber;

  /* Start with the input that <sqfp> has already buffered: the rest
   * of <buf>, then the rest of <mem>. In character-based parsers,
   * <buf> points into <mem> and loadbuf() leaves mpos == mn, so the
   * second part is empty. In line-based parsers, <buf> is a copy of
   * the current line, and the rest of <mem> follows it. Either way,
   * <sqfp->fp> is positioned at the input byte after mem[mn-1],
   * because loadmem() only does sequential fread()'s.
   */
  if (sqfp->nc > sqfp->bpos && (status = chunk_append(chu, sqfp->buf + sqfp->bpos, sqfp->nc - sqfp->bpos)) != eslOK) goto ERROR;
  if (sqfp->mn > sqfp->mpos && (status = chunk_append(chu, sqfp->mem + sqfp->mpos, sqfp->mn - sqfp->mpos)) != eslOK) goto ERROR;

  /* Scan for the record start that ends the chunk - a \n at position
   * j >= nbytes-1, followed by the prefix - reading more input as
   * needed. Since j >= 0, the chunk can't end at position 0: every
   * chunk holds at least one record.
   */
  j = nbytes - 1;
  while (cut == -1)
    {
      while (j < chu->n - plen)       // a \n at <j> leaves room for a whole prefix after it
        {
          if ((nlp = memchr(chu->mem + j, '\n', chu->n - plen - j)) == NULL) { j = chu->n - plen; break; }
          j = nlp - chu->mem;
          if (memcmp(nlp + 1, sqfp->recstart, plen) == 0) { cut = j + 1; break; }
          j++;
        }
      if (cut != -1 || is_eof) break;

      /* Read up to <nbytes> + <plen> first, then a buffer's worth at
       * a time. This keeps the bytes past <cut> to less than
       * eslSQFILE_READBUFSIZE + plen, plus whatever was already
       * buffered.
       */
      want = ESL_MAX(nbytes + plen - chu->n, eslSQFILE_READBUFSIZE);
      if ((status = chunk_grow(chu, chu->n + want)) != eslOK) goto ERROR;
      nread   = fread(chu->mem + chu->n, sizeof(char), want, sqfp->fp);
      chu->n += nread;
      if (nread < (size_t) want)
        {
          if (ferror(sqfp->fp)) ESL_XEXCEPTION(eslESYS, "esl_sqfile_ReadChunk(): fread() failed");
          is_eof = TRUE;
        }
    }
  if (cut == -1) cut = chu->n;   // EOF: the chunk is the rest of the input
  ncarry = chu->n - cut;

  /* Put the bytes past the chunk back into <sqfp> as the start of its
   * next input, and reload its buffer. Now <sqfp> is at the record
   * start where the chunk ends, just as if it had Read() each record
   * in the chunk.
   */
  if (ncarry > sqfp->allocm) {
    ESL_REALLOC(sqfp->mem, ncarry);
    sqfp->allocm = (int) ncarry;
  }
  if (ncarry > 0) memcpy(sqfp->mem, chu->mem + cut, ncarry);
  sqfp->mn         = (int) ncarry;   // ncarry < eslSQFILE_READBUFSIZE + plen + what was already buffered, so it fits in an int
  sqfp->mpos       = 0;
  sqfp->moff       = chu->offset + cut;
  sqfp->nc         = 0;      // so loadbuf() doesn't count a line
  sqfp->bpos       = 0;
  sqfp->linenumber = -1;     // unknown, because we don't count lines in the chunk
  chu->n           = cut;
  if ((status = loadbuf(sqfp)) != eslOK && status != eslEOF) goto ERROR;

  return (chu->n > 0 ? eslOK : eslEOF);

 ERROR:
  chu->n = 0;
  return status;
}


/* Function:  esl_sqfile_CreateChunkParser()
 * Synopsis:  Create a parser for chunks read from <sqfp>.
 *
 * Purpose:   Create a new chunk parser <*ret_chunkfp>, for parsing
 *            input chunks that <esl_sqfile_ReadChunk()> reads with
 *            the reader <sqfp>.  Each worker thread that parses
 *            chunks needs its own chunk parser.
 *
 *            The reader <sqfp> must be fully configured already.  Its
 *            configuration is copied into the parser <*ret_chunkfp>.
 *
 *            The chunk parser keeps a pointer to <sqfp->abc> (in
 *            digital mode), so the alphabet must remain valid while
 *            the chunk parser is in use. The chunk parser is
 *            independent of <sqfp> once created.
 *
 * Returns:   <eslOK> on success, and <*ret_chunkfp> is the new chunk parser.
 *
 * Throws:    <eslEINVAL> if <sqfp> can't be read in chunks.
 *            <eslEMEM> on allocation failure.
 *            On exceptions, <*ret_chunkfp> is <NULL>.
 */
int
esl_sqfile_CreateChunkParser(const ESL_SQFILE *sqfp, ESL_SQFILE **ret_chunkfp)
{
  ESL_SQFILE *chunkfp = NULL;
  int         status;

  if (sqfp->recstart == NULL) ESL_XEXCEPTION(eslEINVAL, "esl_sqfile_CreateChunkParser(): this input format can't be read in chunks");

  ESL_ALLOC(chunkfp, sizeof(ESL_SQFILE));
  sqfile_init(chunkfp);
  chunkfp->mode         = eslSQFILE_MEM;
  if ((status = esl_strdup(sqfp->filename, -1, &(chunkfp->filename))) != eslOK) goto ERROR;  // for diagnostics

  chunkfp->do_digital   = sqfp->do_digital;
  chunkfp->abc          = sqfp->abc;
  chunkfp->format       = sqfp->format;
  memcpy(chunkfp->inmap, sqfp->inmap, sizeof(ESL_DSQ) * 128);
  chunkfp->is_linebased = sqfp->is_linebased;
  chunkfp->eof_is_ok    = sqfp->eof_is_ok;
  chunkfp->parse_header = sqfp->parse_header;
  chunkfp->parse_end    = sqfp->parse_end;
  chunkfp->recstart     = sqfp->recstart;

  *ret_chunkfp = chunkfp;
  return eslOK;

 ERROR:
  esl_sqfile_Close(chunkfp);
  *ret_chunkfp = NULL;
  return status;
}


/* Function:  esl_sqfile_SetChunk()
 * Synopsis:  Point a chunk parser at a new chunk.
 *
 * Purpose:   Set chunk parser <chunkfp> to parse the records in chunk
 *            <chu>. Then <esl_sqfile_Read(chunkfp, sq)> returns each
 *            record in turn, then <eslEOF>.
 *
 *            The chunk parser borrows <chu->mem> without modifying
 *            it. The caller keeps ownership of <chu>, and must not
 *            change or free it while <chunkfp> is still parsing it.
 *
 *            Record offsets in each <ESL_SQ> are input offsets, the
 *            same as <esl_sqfile_Read()> on the input would give.
 *            Parse error messages give the line
 *            number if <chu->linenumber> is known, and the input
 *            byte offset if it isn't.
 *
 * Returns:   <eslOK> on success.
 *            <eslEOF> if <chu> is empty.
 *
 * Throws:    <eslEINVAL> if <chunkfp> isn't a chunk parser.
 *            <eslEMEM> on allocation failure.
 */
int
esl_sqfile_SetChunk(ESL_SQFILE *chunkfp, const ESL_SQFILE_CHUNK *chu)
{
  if (chunkfp->mode != eslSQFILE_MEM || chunkfp->recstart == NULL)
    ESL_EXCEPTION(eslEINVAL, "esl_sqfile_SetChunk(): <chunkfp> isn't a chunk parser");

  chunkfp->mem        = chu->mem;     // borrowed; esl_sqfile_Close() doesn't free <mem> in MEM mode
  chunkfp->allocm     = 0;
  chunkfp->mn         = chu->n;
  chunkfp->mpos       = 0;
  chunkfp->moff       = chu->offset;
  chunkfp->nc         = 0;            // so loadbuf() doesn't count a line
  chunkfp->bpos       = 0;
  chunkfp->L          = -1;
  chunkfp->linenumber = chu->linenumber;
  chunkfp->currpl     = -1;
  chunkfp->curbpl     = -1;
  chunkfp->prvrpl     = -1;
  chunkfp->prvbpl     = -1;
  chunkfp->errbuf[0]  = '\0';
  return loadbuf(chunkfp);            // eslOK, or eslEOF if <chu> is empty; or throws eslEMEM
}
/*------------- end, sequence reading (sequential, chunked) ----------*/



/*****************************************************************
 * 5. Sequence writing
 *****************************************************************/

/* Function:  esl_sqfile_Write()
 * Synopsis:  Write a sequence to a file.
 *
 * Purpose:   Write sequence <s> to an open FILE <fp> in file format
 *            <format>.
 * 
 *            If <update> is <TRUE>, set the offsets for sequence <s>.
 *            
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslEMEM> on allocation error.
 *            <eslEWRITE> on system write error, such as filled disk.
 */
int
esl_sqfile_Write(FILE *fp, ESL_SQ *s, int format, int update)
{
  ESL_MSA *msa;
  int status;

  if (esl_sqfile_IsAlignment(format))
    {
      if ((status = convert_sq_to_msa(s, &msa)) != eslOK) return status;
      status = esl_msafile_Write(fp, msa, format);
      esl_msa_Destroy(msa);
      return status;
    }

  switch (format) {
  case eslSQFILE_FASTA:   
  case eslSQFILE_HMMPGMD:
    status = esl_sqfile_WriteFasta(fp, s, update); 
    break;
  default: 
    ESL_EXCEPTION(eslEINCONCEIVABLE, "can't write that format");
  }
  return status;
}

/* Function:  esl_sqfile_Echo()
 * Synopsis:  Echo a sequence's record onto output stream.
 *
 * Purpose:   Given a complete <sq> that we have read by some means
 *            from an open <sqfp>; echo that sequence's record
 *            onto the output stream <ofp>. 
 *
 *            This allows records to be regurgitated exactly as they
 *            appear, rather than writing the subset of information
 *            stored in an <ESL_SQ>. <easel sfetch> in the miniapps uses
 *            this, for example.
 *            
 *            Because this relies on repositioning the <sqfp>, it
 *            cannot be called on non-positionable streams (stdin or
 *            gzipped files). Because it relies on the sequence lying
 *            in a contiguous sequence of bytes in the file, it cannot
 *            be called on a sequence in a multiple alignment file.
 *            Trying to do so throws an <eslEINVAL> exception.
 *            
 * Returns:   <eslOK> on success.
 * 
 * Throws:    <eslEINVAL>   if <sqfp> isn't a repositionable sequence file.
 *            <eslECORRUPT> if we run out of data, probably from bad offsets
 *            <eslEMEM>     on allocation failure.
 *            <eslESYS>     on system call failures.
 */
int
esl_sqfile_Echo(ESL_SQFILE *sqfp, const ESL_SQ *sq, FILE *ofp)
{
  int64_t save_linenumber;
  int     save_currpl;
  int     save_curbpl;
  int     save_prvrpl;
  int     save_prvbpl;
  int64_t save_L;
  int     n;
  int     nwritten;
  int     status;

  if (! sqfp->is_seekable)                  ESL_EXCEPTION(eslEINVAL, "can't Echo() a sequence from a non-seekable sequence input");
  if (sq->roff == -1 || sq->eoff == -1)     ESL_EXCEPTION(eslEINVAL, "can't Echo() a sequence without disk offset info");

  save_linenumber = sqfp->linenumber;
  save_currpl     = sqfp->currpl;
  save_curbpl     = sqfp->curbpl;
  save_prvrpl     = sqfp->prvrpl;
  save_prvbpl     = sqfp->prvbpl;
  save_L          = sqfp->L;

  status = esl_sqfile_Position(sqfp, sq->roff);
  if      (status == eslEOF) ESL_EXCEPTION(eslECORRUPT, "repositioning failed; bad offset?");
  else if (status != eslOK)  return status;

  while (sqfp->boff + sqfp->nc <= sq->eoff)
    {
      if ((int) fwrite(sqfp->buf, sizeof(char), sqfp->nc, ofp) != sqfp->nc) ESL_EXCEPTION(eslESYS, "fwrite() failed");
      if (loadbuf(sqfp) != eslOK)  ESL_EXCEPTION(eslECORRUPT, "repositioning failed; bad offset?");
    } 
  n =  sq->eoff - sqfp->boff + 1;
  nwritten = fwrite(sqfp->buf, sizeof(char), n, ofp);
  if (nwritten != n) ESL_EXCEPTION(eslESYS, "fwrite() failed");

  status = esl_sqfile_Position(sqfp, sq->roff);
  if      (status == eslEOF) ESL_EXCEPTION(eslECORRUPT, "repositioning failed; bad offset?");
  else if (status != eslOK)  return status;

  sqfp->linenumber = save_linenumber;
  sqfp->currpl     = save_currpl;
  sqfp->curbpl     = save_curbpl;
  sqfp->prvrpl     = save_prvrpl;
  sqfp->prvbpl     = save_prvbpl;
  sqfp->L          = save_L;
  return eslOK;  
}



/* Function:  esl_sqfile_WriteFasta()
 * Synopsis:  Write a sequence in FASTA format
 *
 * Purpose:   Write sequence <sq> in FASTA format to the open stream <fp>.
 * 
 *            If <save_offsets> is TRUE, then store record, data, and end 
 *            offsets in <sq>; this ability is used by unit tests.
 *
 * Returns:   <eslOK> on success.
 *             
 * Throws:    <eslEMEM> on allocation failure.
 *            <eslEWRITE> on system write error.
 */
int
esl_sqfile_WriteFasta(FILE *fp, ESL_SQ *sq, int save_offsets)
{
  char     buf[61];
  int64_t  pos;

  if (save_offsets) sq->roff = ftello(fp);
  if (fprintf(fp, ">%s", sq->name)                     < 0) ESL_EXCEPTION_SYS(eslEWRITE, "fasta seq write failed");
  if (sq->acc[0]  != 0 && fprintf(fp, " %s", sq->acc)  < 0) ESL_EXCEPTION_SYS(eslEWRITE, "fasta seq write failed");
  if (sq->desc[0] != 0 && fprintf(fp, " %s", sq->desc) < 0) ESL_EXCEPTION_SYS(eslEWRITE, "fasta seq write failed");
  if (save_offsets) sq->hoff = ftello(fp);
  if (fputc('\n', fp)                                  < 0) ESL_EXCEPTION_SYS(eslEWRITE, "fasta seq write failed");

  buf[60] = '\0';
  if (save_offsets) sq->doff = ftello(fp);
  for (pos = 0; pos < sq->n; pos += 60)
  {
      if (sq->dsq != NULL) esl_dsq_TextizeN(sq->abc, sq->dsq+pos+1, 60, buf);
      else                 strncpy(buf, sq->seq+pos, 60);
      if (fprintf(fp, "%s\n", buf) < 0) ESL_EXCEPTION_SYS(eslEWRITE, "fasta seq write failed");
  }
  if (save_offsets) sq->eoff = ftello(fp) - 1;
  return eslOK;
}
/*------------------ end, sequence writing  ---------------------*/



/*****************************************************************
 * 6. Miscellaneous functions
 *****************************************************************/ 

/* Function:  esl_sqfile_GetErrorBuf()
 * Synopsis:  Return ptr to the error buffer
 *
 * Purpose:   Returns the pointer to the error buffer.
 *            Each parser is responsible for formatting
 *            a zero terminated string describing the
 *            error condition.
 *
 * Returns:   A pointer to the error message.
 */
const char *
esl_sqfile_GetErrorBuf(const ESL_SQFILE *sqfp)
{
  return sqfp->errbuf;
}


/* Function:  esl_sqfile_IsRewindable()
 * Synopsis:  Return <TRUE> if <sqfp> can be rewound.
 *
 * Purpose:   Returns <TRUE> if <sqfp> can be rewound (positioned 
 *            to an offset of zero), in order to read it a second
 *            time.
 */
int
esl_sqfile_IsRewindable(const ESL_SQFILE *sqfp)
{
  return (sqfp->mode == eslSQFILE_FILE || sqfp->is_seekable);
}


/* Function:  esl_sqfile_IsAlignment()
 * Synopsis:  Return TRUE for alignment file format codes.
 *
 * Purpose:   Returns TRUE if <fmt> is an alignment file
 *            format code; else returns FALSE.
 *            
 *            This function only checks the convention
 *            that <fmt> codes $<$100 are unaligned formats,
 *            and $\geq$100 are aligned formats. It does
 *            not check that <fmt> is a recognized format
 *            code.
 */
int
esl_sqfile_IsAlignment(int fmt)
{
  return (fmt >= 100 ? TRUE : FALSE);
}


/* Function:  esl_sqfile_EncodeFormat()
 * Synopsis:  Convert a string to an internal format code.
 *
 * Purpose:   Given <fmtstring>, return format code.  For example, if
 *            <fmtstring> is "fasta", returns <eslSQFILE_FASTA>. Returns 
 *            <eslSQFILE_UNKNOWN> if <fmtstring> doesn't exactly match a 
 *            known format.
 *            
 *            Matching is case insensitive; fasta, FASTA, and FastA
 *            all return <eslSQFILE_FASTA>, for example.
 */
int
esl_sqfile_EncodeFormat(char *fmtstring)
{
  if (strcasecmp(fmtstring, "fasta")     == 0) return eslSQFILE_FASTA;
  if (strcasecmp(fmtstring, "embl")      == 0) return eslSQFILE_EMBL;
  if (strcasecmp(fmtstring, "genbank")   == 0) return eslSQFILE_GENBANK;
  if (strcasecmp(fmtstring, "ddbj")      == 0) return eslSQFILE_DDBJ;
  if (strcasecmp(fmtstring, "uniprot")   == 0) return eslSQFILE_UNIPROT;
  if (strcasecmp(fmtstring, "daemon")    == 0) return eslSQFILE_DAEMON;
  if (strcasecmp(fmtstring, "hmmpgmd")   == 0) return eslSQFILE_HMMPGMD;
  if (strcasecmp(fmtstring, "fmindex")   == 0) return eslSQFILE_FMINDEX;
  return esl_msafile_EncodeFormat(fmtstring);
}

/* Function:  esl_sqfile_DecodeFormat()
 * Synopsis:  Returns descriptive string for file format code.
 *
 * Purpose:   Given a format code <fmt>, returns a string label for
 *            that format. For example, if <fmt> is <eslSQFILE_FASTA>,
 *            returns "FASTA". 
 */
char *
esl_sqfile_DecodeFormat(int fmt)
{
  if (esl_sqfile_IsAlignment(fmt)) return esl_msafile_DecodeFormat(fmt);

  switch (fmt) {
  case eslSQFILE_UNKNOWN:    return "unknown";
  case eslSQFILE_FASTA:      return "FASTA";
  case eslSQFILE_EMBL:       return "EMBL";
  case eslSQFILE_GENBANK:    return "GenBank";
  case eslSQFILE_DDBJ:       return "DDBJ";
  case eslSQFILE_UNIPROT:    return "UniProt";
  case eslSQFILE_DAEMON:     return "daemon";
  case eslSQFILE_HMMPGMD:    return "hmmpgmd";
  case eslSQFILE_FMINDEX:    return "fmindex";
  default:                   break;
  }
  esl_exception(eslEINVAL, FALSE, __FILE__, __LINE__,  "no such sqfile format code %d", fmt);
  return NULL;
}


/* Function:  esl_sqfile_Position()
 * Synopsis:  Reposition an open sequence file to an offset.
 *
 * Purpose:   Reposition an open <sqfp> to offset <offset>.
 *            <offset> would usually be the first byte of a
 *            desired sequence record.
 *            
 *            Only normal (unaligned) sequence files can be positioned
 *            to a nonzero offset. If <sqfp> corresponds to a standard
 *            input stream or gzip -dc stream, it may not be
 *            repositioned. If <sqfp> corresponds to a multiple
 *            sequence alignment file, the only legal <offset> is 0,
 *            to rewind the file to the beginning and be able to read
 *            the entire thing again.
 *            
 *            After <esl_sqfile_Position()> is called on a nonzero
 *            <offset>, <sqfp->linenumber> and other bookkeeping
 *            information is unknown.  If caller knows it, it should
 *            set it explicitly.
 *            
 *            See the SSI module for manipulating offsets and indices.
 *
 * Returns:   <eslOK>     on success;
 *            <eslEOF>    if no data can be read from this position.
 *
 * Throws:    <eslESYS> if the fseeko() or fread() call fails.
 *            <eslEMEM> on (re-)allocation failure.
 *            <eslEINVAL> if the <sqfp> is not positionable, or <offset> is invalid.
 *            <eslENOTFOUND> if in trying to rewind an alignment file  
 *              by closing and reopening it, the open fails.
 *
 *            On errors, the state of <sqfp> is indeterminate, and
 *            it should not be used again.
 */
int
esl_sqfile_Position(ESL_SQFILE *sqfp, off_t offset)
{
  int status;

  if (offset < 0) ESL_EXCEPTION(eslEINVAL, "negative offset to esl_sqfile_Position()");
  if (sqfp->afp) {
    if (offset > 0)                   ESL_EXCEPTION(eslEINVAL, "can't use esl_sqfile_Position() w/ nonzero offset on MSA file");
    if (sqfp->mode != eslSQFILE_FILE) ESL_EXCEPTION(eslEINVAL, "can only rewind an MSA input if it's a file we can reopen");
  } else if (! sqfp->is_seekable)     ESL_EXCEPTION(eslEINVAL, "can't Position() in a nonseekable input (stdin, pipe, .gz, memory)");
  /* now we have one of two situations:
   *   1. reading unaligned format, and the <sqfp->fp> is seekable to any offset >= 0
   *   2. reading MSA format, and we can only rewind to offset=0 by closing/reopening the file.
   */

  if (esl_sqfile_IsAlignment(sqfp->format)) 
    { /* msa file: close and reopen. maybe sometime we'll have esl_msafile_Rewind() */
      /* we have already verified that offset==0 for MSA file */
      /* one workaround: for PHYLIP format, we may need a custom namewidth. Copy the <fmtd> info. */
      ESL_MSAFILE_FMTDATA fmtd;
      esl_msafile_fmtdata_Copy(&(sqfp->afp->fmtd), &fmtd);

      esl_msafile_Close(sqfp->afp);
      if (sqfp->msa) esl_msa_Destroy(sqfp->msa);
      sqfp->afp = NULL;
      sqfp->msa = NULL;
      sqfp->idx = 0;
      
      /* we know we successfully opened it the first time, so a
         failure to reopen is an exception, not a user-reportable
         normal error. ENOTFOUND is the only normal error;
         EFORMAT error can't occur because we know the format and
         don't use autodetection.
       */
      status = esl_msafile_Open(NULL, sqfp->filename, NULL, sqfp->format, &fmtd, &(sqfp->afp));
      if      (status == eslENOTFOUND) ESL_EXCEPTION(eslENOTFOUND, "failed to reopen alignment file");
      else if (status != eslOK)        return status;
    }
  else /* normal case: unaligned sequence file */
    {
      if (fseeko(sqfp->fp, offset, SEEK_SET) != 0) ESL_EXCEPTION(eslESYS, "fseeko() failed");

      sqfp->currpl     = -1;
      sqfp->curbpl     = -1;
      sqfp->prvrpl     = -1;
      sqfp->prvbpl     = -1;
      sqfp->linenumber = (offset == 0) ? 1 : -1;  // -1 is "unknown" 
      sqfp->L          = -1;
      sqfp->nc         = 0;                      // so loadbuf() doesn't count a line
      sqfp->mpos       = sqfp->mn;               // this forces loadbuf to load new data 
      if ((status = loadbuf(sqfp)) != eslOK) return status;

      /* Rewinding a file with a file header: skip the header again, as sqfile_configure() did when we opened it. */
      if (offset == 0 && sqfp->format == eslSQFILE_HMMPGMD && (status = fileheader_hmmpgmd(sqfp)) != eslOK) return status;
    }
  return eslOK;
}

/* Function:  esl_sqfile_Ignore()
 * Synopsis:  Sets the input map to ignore one or more input characters.
 *
 * Purpose:   Set the input map of the open <sqfp> to allow
 *            the characters in the string <ignored> to appear
 *            in input sequences. These characters will be ignored.
 *
 *            For example, an application might want to ignore '*'
 *            characters in its sequence input, because some translated
 *            peptide files use '*' to indicate stop codons.
 *            
 * Returns:   <eslOK> on success.
 */
int
esl_sqfile_Ignore(ESL_SQFILE *sqfp, const char *ignored)
{
  int i;
  for (i = 0; ignored[i] != '\0'; i++)
    sqfp->inmap[(int) ignored[i]] = eslDSQ_IGNORED;
  return eslOK;
}

/* Function:  esl_sqfile_Accept()
 * Synopsis:  Add more characters to a text-mode sqfile's inmap.
 * Incept:    SRE, Sun 01 Jun 2025 [B6 920 SAN-BOS]
 *
 * Purpose:   Add each character in the <accepted> string to the input
 *            map for <sqfp>. By default, text mode input from
 *            unaligned seqfile formats allows a-zA-Z and * as input
 *            sequence residue characters.
 *
 *            This should be called immediately after opening the
 *            <sqfp>, before the first call to esl_sqfile_Read().
 *
 *            This only works for a text mode <sqfp>. You can't
 *            extend a digital alphabet that's already defined (not
 *            without making a new custom alphabet). You can, however,
 *            have a digital alphabet accept additional input chars
 *            and map them to the digital alphabet's "unknown residue"
 *            code: see <esl_sqfile_AcceptAs()>.
 *
 * Args:      sqfp     - recently opened seqfile, in text mode
 *            accepted - string of chars to add to the inmap
 *
 * Returns:   <eslOK> on success
 *
 * Throws:    <eslEINVAL> if called on a digital-mode <sqfp>. You can't
 *            extend a digital alphabet that's already defined (not
 *            without making a new custom alphabet).
 *
 * Xref:      [2025/0531-easel-reformat]
 */
int
esl_sqfile_Accept(ESL_SQFILE *sqfp, const char *accepted)
{
  int i;
  
  if (sqfp->do_digital)
    ESL_EXCEPTION(eslEINVAL, "bad esl_sqfile_Accept(): a digital alphabet can't accept additional chars");

  for (i = 0; accepted[i] != '\0'; i++)
    sqfp->inmap[(int) accepted[i]] = accepted[i];

  return eslOK;
}

/* Function:  esl_sqfile_AcceptAs()
 * Synopsis:  Map a list of additional characters.
 *
 * Purpose:   Set the input map of the open <sqfp> to allow the 
 *            characters in the string <accepted> to appear in 
 *            input sequences. These characters will all be 
 *            mapped to the character <readas> (or, for digital
 *            sequence input, to the digitized representation 
 *            of the text character <readas> in the <sqfp>'s
 *            digital alphabet).
 *            
 *            For example, an application might want to read
 *            '*' as 'X' when reading translated peptide files
 *            that use '*' to indicate a stop codon.
 *
 * Returns:   <eslOK> on success.
 */
int
esl_sqfile_AcceptAs(ESL_SQFILE *sqfp, const char *accepted, char readas)
{
  int i;
  
  if (sqfp->do_digital) {
    for (i = 0; accepted[i] != '\0'; i++)
      sqfp->inmap[(int) accepted[i]] = esl_abc_DigitizeSymbol(sqfp->abc, readas);
  } else {
    for (i = 0; accepted[i] != '\0'; i++)
      sqfp->inmap[(int) accepted[i]] = readas;
  }
  return eslOK;
}
/*--------------- end, miscellaneous functions ------------------*/



/*****************************************************************
 * 7. Sequence/subsequence fetching, random access [with <ssi>]
 *****************************************************************/

/* Function:  esl_sqfile_OpenSSI()
 * Synopsis:  Opens an SSI index associated with a sequence file.
 *
 * Purpose:   Opens an SSI index file associated with the already open
 *            sequence file <sqfp>. If successful, the necessary
 *            information about the open SSI file is stored internally
 *            in <sqfp>.
 *            
 *            The SSI index file name is determined in one of two
 *            ways, depending on whether a non-<NULL> <ssifile_hint>
 *            is provided.
 *            
 *            If <ssifile_hint> is <NULL>, the default for
 *            constructing the SSI filename from the sequence
 *            filename, by using exactly the same path (if any) for
 *            the sequence filename, and appending the suffix <.ssi>.
 *            For example, the SSI index for <foo> is <foo.ssi>, for
 *            <./foo.fa> is <./foo.fa.ssi>, and for
 *            </my/path/to/foo.1.fa> is </my/path/to/foo.1.fa.ssi>.
 *            
 *            If <ssifile_hint> is <non-NULL>, this exact fully
 *            qualified path is used as the SSI file name.
 *
 * Returns:   <eslOK> on success, and <sqfp->ssi> is now internally
 *            valid.
 *            
 *            <eslENOTFOUND> if no SSI index file is found;
 *            <eslEFORMAT> if it's found, but appears to be in incorrect format;
 *            <eslERANGE> if the SSI file uses 64-bit offsets but we're on
 *            a system that doesn't support 64-bit file offsets.
 *
 * Throws:    <eslEINVAL> if the open sequence file <sqfp> doesn't
 *            correspond to a normal sequence flatfile -- we can't
 *            random access in .gz compressed files, standard input,
 *            or multiple alignment files that we're reading
 *            sequentially.
 *            
 *            Throws <eslEMEM> on allocation error.
 */
int
esl_sqfile_OpenSSI(ESL_SQFILE *sqfp, const char *ssifile_hint)
{
  int status;

  if (! sqfp->is_seekable) ESL_EXCEPTION(eslEINVAL, "can't open an SSI index for a non-seekable sequence input");  
  if (sqfp->afp)           ESL_EXCEPTION(eslEINVAL, "can't open an SSI index for sequential input from an MSA");

  if (ssifile_hint == NULL) {
    if ((status = esl_strdup(sqfp->filename, -1, &(sqfp->ssifile)))           != eslOK) return status;
    if ((status = esl_strcat(&(sqfp->ssifile), -1, ".ssi", 4))                != eslOK) return status;
  } else {
    if ((status = esl_strdup(ssifile_hint, -1, &(sqfp->ssifile)))             != eslOK) return status;
  }

  return esl_ssi_Open(sqfp->ssifile, &(sqfp->ssi));
}



/* Function:  esl_sqfile_PositionByKey()
 * Synopsis:  Use SSI to reposition seq file to a particular sequence.
 *
 * Purpose:   Reposition <sqfp> so that the next sequence we read will
 *            be the one named (or accessioned) <key>.
 *            
 *            <sqfp->linenumber> is reset to be relative to the start
 *            of the record named <key>, rather than the start of the
 *            file.
 *
 * Returns:   <eslOK> on success, and the file <sqfp> is repositioned
 *            so that the next <esl_sqfile_Read()> call will read the
 *            sequence named <key>.
 *            
 *            Returns <eslENOTFOUND> if <key> isn't found in the
 *            index; in this case, the position of <sqfp> in the file
 *            is unchanged.
 *            
 *            Returns <eslEFORMAT> if something goes wrong trying to
 *            read the index, almost certainly indicating a format
 *            problem in the SSI file.
 *            
 *            Returns <eslEOF> if, after repositioning, we fail to
 *            load the next line or buffer from the sequence file;
 *            this probably also indicates a format problem in the SSI
 *            file.
 * 
 * Throws:    <eslEMEM>   on allocation error;
 *            <eslEINVAL> if there's no open SSI index in <sqfp>;
 *            <eslESYS>   if the <fseek()> fails.
 *            
 *            In all these cases, the state of <sqfp> becomes
 *            undefined, and the caller should not use it again.
 */
int
esl_sqfile_PositionByKey(ESL_SQFILE *sqfp, const char *key)
{
  uint16_t fh;
  off_t    offset;
  int      status;

  if (sqfp->ssi == NULL) ESL_EXCEPTION(eslEINVAL,"Need an open SSI index to call esl_sqfile_PositionByKey()");
  if ((status = esl_ssi_FindName(sqfp->ssi, key, &fh, &offset, NULL, NULL)) != eslOK) return status;
  return esl_sqfile_Position(sqfp, offset);
}


/* Function:  esl_sqfile_PositionByNumber()
 * Synopsis:  Use SSI to reposition by sequence number
 *
 * Purpose:   Reposition <sqfp> so that the next sequence we 
 *            read will be the <which>'th sequence, where <which>
 *            is <0..sqfp->ssi->nprimary-1>. 
 *            
 *            <sqfp->linenumber> is reset to be relative to the start
 *            of the record named <key>, rather than the start of the
 *            file.
 *
 * Returns:   <eslOK> on success, and the file <sqfp> is repositioned.
 *            
 *            Returns <eslENOTFOUND> if there is no sequence number
 *            <which> in the index; in this case, the position of
 *            <sqfp> in the file is unchanged.
 *            
 *            Returns <eslEFORMAT> if something goes wrong trying to
 *            read the index, almost certainly indicating a format
 *            problem in the SSI file.
 *            
 *            Returns <eslEOF> if, after repositioning, we fail to
 *            load the next line or buffer from the sequence file;
 *            this probably also indicates a format problem in the SSI
 *            file.
 * 
 * Throws:    <eslEMEM>   on allocation error;
 *            <eslEINVAL> if there's no open SSI index in <sqfp>;
 *            <eslESYS>   if the <fseek()> fails.
 *            
 *            In all these cases, the state of <sqfp> becomes
 *            undefined, and the caller should not use it again.
 */
int
esl_sqfile_PositionByNumber(ESL_SQFILE *sqfp, int which)
{
  uint16_t fh;
  off_t    offset;
  int      status;

  if (sqfp->ssi == NULL) ESL_EXCEPTION(eslEINVAL,"Need open SSI index to call esl_sqfile_PositionByNumber()");
  if ((status = esl_ssi_FindNumber(sqfp->ssi, which, &fh, &offset, NULL, NULL, NULL)) != eslOK) return status;
  return esl_sqfile_Position(sqfp, offset);
}


/* Function:  esl_sqfile_Fetch()
 * Synopsis:  Fetch a complete sequence, using SSI indexing.
 *
 * Purpose:   Fetch a sequence named (or accessioned) <key> from
 *            the repositionable, open sequence file <sqfp>.
 *            The open <sqfp> must have an open SSI index.
 *            The sequence is returned in <sq>.
 *
 * Returns:   <eslOK> on soccess.
 *            <eslEINVAL> if no SSI index is present, or if <sqfp> can't
 *            be repositioned.
 *            <eslENOTFOUND> if <source> isn't found in the file.
 *            <eslEFORMAT> if either the index file or the sequence file
 *            can't be parsed, because of unexpected format issues.
 *       
 * Throws:    <eslEMEM> on allocation error.
 */
int
esl_sqfile_Fetch(ESL_SQFILE *sqfp, const char *key, ESL_SQ *sq)
{
  int status;

  if (sqfp->ssi == NULL) ESL_FAIL(eslEINVAL, sqfp->errbuf, "No SSI index for %s; can't fetch sequences", sqfp->filename);
  if ((status = esl_sqfile_PositionByKey(sqfp, key)) != eslOK) return status;
  if ((status = esl_sqfile_Read(sqfp, sq))             != eslOK) return status;
  return eslOK;
}
  
/* Function:  esl_sqfile_FetchInfo()
 * Synopsis:  Fetch a sequence's info, using SSI indexing.
 *
 * Purpose:   Fetch a sequence named (or accessioned) <key> from
 *            the repositionable, open sequence file <sqfp>, reading
 *            all info except the sequence (and secondary structure).
 *            The open <sqfp> must have an open SSI index.
 *            The sequence info is returned in <sq>.
 *
 * Returns:   <eslOK> on soccess.
 *            <eslEINVAL> if no SSI index is present, or if <sqfp> can't
 *            be repositioned.
 *            <eslENOTFOUND> if <source> isn't found in the file.
 *            <eslEFORMAT> if either the index file or the sequence file
 *            can't be parsed, because of unexpected format issues.
 *       
 * Throws:    <eslEMEM> on allocation error.
 */
int
esl_sqfile_FetchInfo(ESL_SQFILE *sqfp, const char *key, ESL_SQ *sq)
{
  int status;

  if (sqfp->ssi == NULL) ESL_FAIL(eslEINVAL, sqfp->errbuf, "No SSI index for %s; can't fetch subsequences", sqfp->filename);
  if ((status = esl_sqfile_PositionByKey(sqfp, key)) != eslOK) return status;
  if ((status = esl_sqfile_ReadInfo(sqfp, sq))       != eslOK) return status;
  return eslOK;
}
  

/* Function:  esl_sqfile_FetchSubseq()
 * Synopsis:  Fetch a subsequence, using SSI indexing.
 *
 * Purpose:   Fetch subsequence <start..end> from a sequence named (or
 *            accessioned) <source>, in the repositionable, open sequence file <sqfp>.
 *            The open <sqfp> must have an SSI index. Put the
 *            subsequence in <sq>. 
 *            
 *            As a special case, if <end> is 0, the subsequence is
 *            fetched all the way to the end, so you don't need to
 *            look up the sequence length <L> to fetch a suffix.
 *            
 *            The caller may want to rename/reaccession/reannotate the
 *            subsequence.  Upon successful return, <sq->name> is set
 *            to <source/start-end>, and <sq->source> is set to
 *            <source> The accession and description <sq->acc> and
 *            <sq->desc> are set to the accession and description of
 *            the source sequence.
 *            
 * Returns:   <eslOK> on success.
 *            <eslEINVAL> if no SSI index is present, or if <sqfp> can't
 *            be repositioned.
 *            <eslENOTFOUND> if <source> isn't found in the file.
 *            <eslEFORMAT> if either the index file or the sequence file
 *            can't be parsed, because of unexpected format issues.
 *            <eslERANGE> if the <start..end> coords don't lie entirely
 *            within the <source> sequence.
 *
 * Throws:    <eslEMEM> on allocation errors.
 *            <eslEINVAL> if <sq> and <sqfp> differ in text/digital mode or alphabet type.
 */
int
esl_sqfile_FetchSubseq(ESL_SQFILE *sqfp, const char *source, int64_t start, int64_t end, ESL_SQ *sq)
{
  uint16_t fh; /* SSI file handle */
  off_t    r_off, d_off;
  int64_t  L;
  int64_t  actual_start;
  int64_t  nskip;
  int64_t  nres;
  int64_t  n;
  int      status;

  if ((status = check_sq_mode(sqfp, sq)) != eslOK) return status;
  if (sqfp->ssi == NULL) ESL_FAIL(eslEINVAL, sqfp->errbuf, "No SSI index for %s; can't fetch subsequences", sqfp->filename);

  /* Find sequence info in the index */
  status = esl_ssi_FindSubseq(sqfp->ssi, source, start, &fh, &r_off, &d_off, &L, &actual_start);
  if      (status == eslENOTFOUND) ESL_FAIL(status, sqfp->errbuf, "Didn't find sequence %s in the index", source);
  else if (status == eslEFORMAT)   ESL_FAIL(status, sqfp->errbuf, "Failure reading SSI index; corrupt or bad format");
  else if (status == eslERANGE)    ESL_FAIL(status, sqfp->errbuf, "Requested start %" PRIi64 " isn't in the sequence %s", start, source);
  else if (status != eslOK)        ESL_FAIL(status, sqfp->errbuf, "Unexpected failure in finding subseq offset");

  /* The special case of end=0, asking for suffix fetch */
  if (end == 0) end = L;

  /* Validate coords if we can */
  if (start > end)       ESL_FAIL(eslERANGE, sqfp->errbuf, "Subsequence start %" PRIi64 " is greater than end %" PRIi64 "\n", start, end);
  if (L > 0 && end > L)  ESL_FAIL(eslERANGE, sqfp->errbuf, "Subsequence end %" PRIi64 " is greater than length %" PRIi64 "\n", end, L);

  /* Position the file at the record header; read the header info */
  status = esl_sqfile_Position(sqfp, r_off);
  if      (status == eslEOF)    ESL_FAIL(status, sqfp->errbuf, "Position appears to be off the end of the file");
  else if (status == eslEINVAL) ESL_FAIL(status, sqfp->errbuf, "Sequence file is not repositionable");
  else if (status != eslOK)     ESL_FAIL(status, sqfp->errbuf, "Failure in positioning sequence file");
  if ((status = sqfp->parse_header(sqfp, sq)) != eslOK) return status;

  /* Position the file close to the subseq: either at the start of the line
   * where the subseq starts, or exactly at the residue.
   */
  if (d_off != 0) 
    {
      status = esl_sqfile_Position(sqfp, d_off);
      if      (status == eslEOF)    ESL_FAIL(eslERANGE, sqfp->errbuf, "Position appears to be off the end of the file");
      else if (status == eslEINVAL) ESL_FAIL(status,    sqfp->errbuf, "Sequence file is not repositionable");
      else if (status != eslOK)     ESL_FAIL(status,    sqfp->errbuf, "Failure in positioning sequence file");
    }
  /* even if we didn't have a data offset, we're positioned at the
   * start of the sequence anyway, because we parsed the full header 
   */
  nskip = start - actual_start; /* how many residues do we still need to skip to reach start       */
  nres  = end - start + 1;      /* how many residues do we need to read as subseq                  */

  if ((status = esl_sq_GrowTo(sq, nres)) != eslOK) return status;
  status = read_nres(sqfp, sq, nskip, nres, &n);
  if (status != eslOK || n < nres) ESL_EXCEPTION(eslEINCONCEIVABLE, "Failed to fetch subsequence residues -- corrupt coords?");

  /* Set the coords */
  sq->start = start;
  sq->end   = end;
  sq->C     = 0;
  sq->W     = sq->n;
  sq->L     = (L > 0 ? L : -1);
  esl_sq_FormatName(sq, "%s/%" PRId64 "-%" PRId64, source, start, end);
  esl_sq_SetSource (sq, source);
  return eslOK;
}  
/*------------- end, random sequence access with SSI -------------------*/


/*****************************************************************
 * 8. Sequence database caching.
 *****************************************************************/ 

/* Function:  esl_sqfile_Cache()
 * Synopsis:  Read a database into memory.
 *
 * Purpose:   Read an entire database into memory building a cached
 *            structure <ESL_SQCACHE>.  The cache structure has basic
 *            information about the database, ie number of sequences
 *            number of residues, etc.
 *
 *            All sequences <ESL_SQ> are in a memory array <sq_list>.
 *            The number of elements in the list is <seq_count>.  The
 *            header pointers, ie name, acc and desc are pointers into
 *            the <header_mem> buffer.  All digitized sequences are pointers
 *            into the <residue_mem> buffer.
 *
 * Returns:   <eslOK> on success.
 *            
 *            Returns <eslEFORMAT> if a parse error is encountered in
 *            trying to read the sequence file.
 *            
 *            Returns <eslENODATA> if the file appears to be empty.
 *
 * Throws:    <eslEMEM> on allocation error;
 */
int  
esl_sqfile_Cache(const ESL_ALPHABET *abc, const char *seqfile, int fmt, const char *env, ESL_SQCACHE **ret_sqcache)
{
  int          status;

  int          n;

  uint32_t     len;
  uint32_t     max;
  uint32_t     count;

  uint64_t     res_size = 1;
  uint64_t     hdr_size = 1;

  ESL_SQFILE  *sqfp    = NULL;

  ESL_SQ      *c       = NULL;
  ESL_SQ      *sq      = NULL;
  ESL_SQCACHE *cache   = NULL;

  ESL_DSQ     *res_ptr = NULL;
  char        *hdr_ptr = NULL;

  /* open the database */
  status = esl_sqfile_OpenDigital(abc, seqfile, fmt, env, &sqfp);
  if (status != eslOK) return status;

  /* if we can't rewind the database, stop now.  */
  if (!esl_sqfile_IsRewindable(sqfp)) return eslFAIL;

  /* loop through the database reading all the sequences */
  max = 0;
  count = 0;
  sq  = esl_sq_CreateDigital(abc);
  while ((status = esl_sqfile_Read(sqfp, sq)) == eslOK) {
    ++count;

    res_size += sq->n + 1;
    if (sq->n > max) max = sq->n;

    len = strlen(sq->name);
    if (len > 0) ++len;
    hdr_size += len;

    len = strlen(sq->acc);
    if (len > 0) ++len;
    hdr_size += len;

    len = strlen(sq->desc);
    if (len > 0) ++len;
    hdr_size += len;

    esl_sq_Reuse(sq);
  }
  if (status != eslEOF) goto ERROR;
  
  /* now that the database information is know, allocate the memory to
   * hold the data.  different memory blocks will be used to hold the
   * redisues and header info.  the idea is that since the header info,
   * ie, name, acc, etc is used infrenquently (only when there is a hit)
   * if some pages need to be swapped out, hopefully it will be the
   * header pages first leaving the sequences in memory.
   */
  ESL_ALLOC(cache, sizeof(ESL_SQCACHE));

  cache->filename    = NULL;
  cache->sq_list     = NULL;
  cache->residue_mem = NULL;
  cache->header_mem  = NULL;

  cache->abc         = abc;
  cache->format      = fmt;
  cache->seq_count   = count;
  cache->res_count   = res_size;
  cache->max_seq     = max;

  cache->res_size    = res_size + 2;
  cache->hdr_size    = hdr_size;

  ESL_ALLOC(cache->filename, strlen(seqfile) + 1);
  strcpy(cache->filename, seqfile);

  ESL_ALLOC(cache->sq_list, sizeof(ESL_SQ) * (count + 1));

  /* different memory blocks will be used to hold the residues and header
   * info.  the idea is that since the header info, ie, name, acc, etc.
   * is used infrenquently (only when there is a hit) if some pages need
   * to be swapped out, hopefully it will be the header pages first
   * leaving the sequences in memory.
   */
  ESL_ALLOC(cache->residue_mem, res_size + 2);
  ESL_ALLOC(cache->header_mem, hdr_size);

  hdr_ptr  = cache->header_mem;
  *hdr_ptr = 0;

  res_ptr  = cache->residue_mem;
  *res_ptr = eslDSQ_SENTINEL;

  /* loop through the database filling in the cache */
  n = 0;
  esl_sqfile_Position(sqfp, 0);
  while ((status = esl_sqfile_Read(sqfp, sq)) == eslOK) {
    c = cache->sq_list + n;

    /* if header fields have been defined, copy them to the cache */
    c->name = hdr_ptr;
    if (sq->name[0] != 0) {
      c->name = hdr_ptr + 1;
      strcpy(c->name, sq->name);
      hdr_ptr += strlen(sq->name) + 1;
    }

    c->acc = hdr_ptr;
    if (sq->acc[0] != 0) {
      c->acc = hdr_ptr + 1;
      strcpy(c->acc, sq->acc);
      hdr_ptr += strlen(sq->acc) + 1;
    }

    c->desc = hdr_ptr;
    if (sq->desc[0] != 0) {
      c->desc = hdr_ptr + 1;
      strcpy(c->desc, sq->desc);
      hdr_ptr += strlen(sq->desc) + 1;
    }

    c->tax_id = sq->tax_id;
    c->seq    = NULL;
    c->ss     = NULL;
    c->nxr    = 0;
    c->xr_tag = NULL;
    c->xr     = NULL;

    /* copy the digitized sequence */
    memcpy(res_ptr + 1, sq->dsq + 1, sq->n + 1);
    c->dsq   = res_ptr;
    c->n     = sq->n;
    res_ptr += sq->n + 1;

    /* Coordinate info */
    c->start = sq->start;
    c->end = sq->end;
    c->C = sq->C;
    c->W = sq->W;
    c->L = sq->L;

    c->source = NULL;

    /* allocated lengths */
    c->nalloc   = -1;
    c->aalloc   = -1;
    c->dalloc   = -1;
    c->salloc   = -1;
    c->srcalloc = -1;

    /* Disk offset bookkeeping */
    c->idx  = n;
    c->roff = sq->roff;
    c->hoff = sq->hoff;
    c->doff = sq->doff;
    c->eoff = sq->eoff;

    c->abc = abc;

    esl_sq_Reuse(sq);
    ++n;
  }
  if (status != eslEOF) goto ERROR;

  /* add on last empty sequence */
  c = cache->sq_list + count;
  *(res_ptr + 1) = eslDSQ_SENTINEL;

  c->name     = hdr_ptr;
  c->acc      = hdr_ptr;
  c->desc     = hdr_ptr;

  c->tax_id   = -1;
  c->seq      = NULL;
  c->ss       = NULL;
  c->nxr      = 0;
  c->xr_tag   = NULL;
  c->xr       = NULL;

  c->dsq      = res_ptr;
  c->n        = 0;

  c->start    = 0;
  c->end      = 0;
  c->C        = 0;
  c->W        = 0;
  c->L        = -1;

  c->source   = NULL;

  c->nalloc   = -1;
  c->aalloc   = -1;
  c->dalloc   = -1;
  c->salloc   = -1;
  c->srcalloc = -1;

  c->idx      = count;
  c->roff     = -1;
  c->hoff     = -1;
  c->doff     = -1;
  c->eoff     = -1;

  c->abc      = NULL;
 
  if (sq != NULL) esl_sq_Destroy(sq);
  esl_sqfile_Close(sqfp);

  *ret_sqcache = cache;

  return eslOK;

ERROR:
  if (sq != NULL) esl_sq_Destroy(sq);
  esl_sqfile_Close(sqfp);

  esl_sqfile_Free(cache);

  return status;
}

/* Function:  esl_sqfile_Free()
 * Synopsis:  Free a cached database <ESL_SQCACHE>.
 *
 * Purpose:   Frees all the memory used to cache the sequence database.
 *
 * Returns:   none.
 */
void  
esl_sqfile_Free(ESL_SQCACHE *sqcache)
{
  if (sqcache == NULL) return;

  if (sqcache->filename    != NULL) free(sqcache->filename);
  if (sqcache->sq_list     != NULL) free(sqcache->sq_list);
  if (sqcache->residue_mem != NULL) free(sqcache->residue_mem);
  if (sqcache->header_mem  != NULL) free(sqcache->header_mem);

  sqcache->abc         = NULL;
  sqcache->filename    = NULL;
  sqcache->sq_list     = NULL;
  sqcache->residue_mem = NULL;
  sqcache->header_mem  = NULL;

  free(sqcache);
}
/*---------------- end, sequence database caching ---------------*/





/*****************************************************************
 *  9. Internal functions (all formats)
 *****************************************************************/


/* loadmem() 
 *
 * Load the next block of data from stream into mem buffer,
 * either concatenating to previous buffer (if we're recording) or
 * overwriting (if not). 
 * 
 * This block is loaded at sqfp->mem + sqfp->mpos.
 * 
 * Upon return:
 * sqfp->mem     now contains up to eslSQFILE_READBUFSIZE more chars
 * sqfp->mpos    is position of first byte in newly read block
 * sqfp->allocm  may have increased by eslSQFILE_READBUFSIZE, if we concatenated
 * sqfp->mn      is # of chars in <mem>; <mn-1> is pos of last byte in new block
 * 
 * Returns <eslEOF> (and mpos == mn) if no new data can be read;
 * Returns <eslOK>  (and mpos < mn) if new data is read. 
 * Throws <eslEMEM> on allocation error.
 */
static int
loadmem(ESL_SQFILE *sqfp)
{
  void *tmp;
  off_t pos;
  int   n = 0;
  int   status;

  /* A seekable input tells us its offset. A stream (stdin, pipe, .gz)
   * can't, and ftello() returns -1, so count bytes instead: a stream
   * starts at offset 0, and each new block starts where the last one
   * ended.
   */
  if (sqfp->mode == eslSQFILE_MEM)
    { /* No more input. Like a file at EOF, offsets now point just past the end of the input. */
      sqfp->moff += sqfp->mn;
      sqfp->mpos  = 0;
      sqfp->mn    = 0;
    }
  else if (sqfp->is_recording == TRUE)
    {
      if (sqfp->mem == NULL) {                                     /* first time init of the offset */
        pos        = ftello(sqfp->fp);
        sqfp->moff = (pos >= 0 ? pos : 0);
      }
      ESL_RALLOC(sqfp->mem, tmp, sizeof(char) * (sqfp->allocm + eslSQFILE_READBUFSIZE));
      sqfp->allocm += eslSQFILE_READBUFSIZE;
      n = fread(sqfp->mem + sqfp->mpos, sizeof(char), eslSQFILE_READBUFSIZE, sqfp->fp);
      sqfp->mn += n;
    }
  else
    {
      pos = ftello(sqfp->fp);
      if      (pos >= 0)          sqfp->moff  = pos;
      else if (sqfp->mem == NULL) sqfp->moff  = 0;          // first block of a stream
      else                        sqfp->moff += sqfp->mn;   // next block of a stream: <mem> held [moff..moff+mn-1]

      if (sqfp->mem == NULL) {
        ESL_ALLOC(sqfp->mem, sizeof(char) * eslSQFILE_READBUFSIZE);
        sqfp->allocm = eslSQFILE_READBUFSIZE;
      }
      sqfp->is_recording = -1;/* no more recording is possible now */
      sqfp->mpos = 0;
      n = fread(sqfp->mem, sizeof(char), eslSQFILE_READBUFSIZE, sqfp->fp); /* see note [1] below */
      sqfp->mn   = n;
    }
  return (n == 0 ? eslEOF : eslOK);

 ERROR:
  return status;
}

/* [1] Be alert for a possible problem above in that fread().
 *     Farrar had inserted an alternative case as follows:
 *     "If we are reading from stdin, buffered read cannot be used
 *      because it will block until EOF or the buffer is full, ie
 *      eslSQFILE_READBUFSIZE characters have been read.  Usually this would
 *      not be a problem, unless stdin is from a pipe.  In that case
 *      if the sequence is less than eslSQFILE_READBUFSIZE we would block.
 *
 *      NOTE:  any changes to the IO stream sqfp->fp, such as fseek, 
 *      might not have any affect on the file descriptor for the stream.
 *
 *   if (sqfp->do_stdin) {
 *     n = read(fileno(sqfp->fp), sqfp->mem, eslSQFILE_READBUFSIZE);
 *   } else {
 *   ...
 *  
 * but that's a bug, because you can't mix read and fread;
 * the i17-stdin.pl test fails, in particular.
 */




/* loadbuf()
 * Set sqfp->buf to contain next line of data, or point to next block.
 * This might just mean working with previously buffered memory in <sqfp->mem>
 * or might require reading new data from <sqfp->fp>.
 *
 * Reset sqfp->boff to be the position of the start of the block/line.
 * Reset sqfp->bpos to 0.
 * Reset sqfp->nc to the number of chars (bytes) in the new block/line.
 * In line-based mode, advance sqfp->linenumber to the new line.
 * Returns eslOK on success; eslEOF if there's no more data in the file.
 * (sqfp->nc == 0 is the same as eslEOF: no data in the new buffer.)
 * Can throw an <eslEMEM> error.
 */
static int
loadbuf(ESL_SQFILE *sqfp)
{
  void *tmp;
  char *nlp;
  int   n;
  int   had_line;
  int   status = eslOK;

  if (! sqfp->is_linebased)
    {
      if (sqfp->mpos >= sqfp->mn) {
        if ((status = loadmem(sqfp)) == eslEMEM) return status;
      }
      sqfp->buf    = sqfp->mem  + sqfp->mpos;
      sqfp->boff   = sqfp->moff + sqfp->mpos;
      sqfp->balloc = 0;
      sqfp->bpos   = 0;
      sqfp->nc     = sqfp->mn - sqfp->mpos;
      sqfp->mpos  += sqfp->nc;
    }
  else
    { /* Copy next line from <mem> into <buf>. Might require new load(s) into <mem>. */
      /* Line-based parsers count lines here: moving from one line to
       * the next advances <linenumber>. We always load a complete
       * line, so if there was a line in <buf> (<nc> > 0) and we load
       * another, the first ended in \n. (Don't look for the \n in
       * <buf>; parsers can modify their copy of the line.) Their
       * inmaps ignore \n, so seebuf() doesn't also count lines.
       * Callers that reset <linenumber> also set <nc> to 0, so the
       * line they load next isn't counted.
       */
      had_line = (sqfp->nc > 0);

      if (sqfp->mpos >= sqfp->mn) {
        if ((status = loadmem(sqfp)) == eslEMEM) return status;
      }
      sqfp->boff = sqfp->moff + sqfp->mpos;      
      sqfp->nc   = 0;
      nlp        = memchr(sqfp->mem + sqfp->mpos, '\n', sqfp->mn - sqfp->mpos);
      while (nlp == NULL) 
        {
          n = sqfp->mn - sqfp->mpos;
          while (sqfp->nc + n + 1 > sqfp->balloc) { /* +1: it'll hold the terminal \0 */
            ESL_RALLOC(sqfp->buf, tmp, sizeof(char) * (sqfp->balloc + eslSQFILE_READBUFSIZE));
            sqfp->balloc += eslSQFILE_READBUFSIZE;
          }
          memcpy(sqfp->buf + sqfp->nc, sqfp->mem + sqfp->mpos, n);
          sqfp->mpos += n;
          sqfp->nc   += n;
          status = loadmem(sqfp);
          if      (status == eslEOF) { break; }
          else if (status != eslOK)  return status;
          nlp = memchr(sqfp->mem + sqfp->mpos, '\n', sqfp->mn - sqfp->mpos);
        }
      if (status != eslEOF) {
        n = nlp - (sqfp->mem + sqfp->mpos) + 1; /* inclusive of \n */
        while (sqfp->nc + n + 1 > sqfp->balloc) { /* +1: it'll hold the terminal \0 */
          ESL_RALLOC(sqfp->buf, tmp, sizeof(char) * (sqfp->balloc + eslSQFILE_READBUFSIZE));
          sqfp->balloc += eslSQFILE_READBUFSIZE;
        }
        memcpy(sqfp->buf + sqfp->nc, sqfp->mem + sqfp->mpos, n);
        sqfp->mpos += n;
        sqfp->nc   += n;
      }
      sqfp->bpos  = 0;
      sqfp->buf[sqfp->nc] = '\0';
      if (had_line && sqfp->nc > 0 && sqfp->linenumber != -1) sqfp->linenumber++;
    }
  return (sqfp->nc == 0 ? eslEOF : eslOK);

 ERROR:
  return status;
}

/* nextchar()
 * 
 * Load next char from sqfp->buf into <*ret_c> and sets sqfp->bpos to
 * its position; usually this is c = sqfp->buf[++sqfp->bpos], but
 * we will refill the buffer w/ fresh fread() when needed, in which
 * case c =  sqfp->buf[0] and sqfp->bpos = 0.
 * 
 * Stepping past a \n advances sqfp->linenumber. (Only in block mode;
 * in line-based mode, loadbuf() counts lines.)
 *
 * Returns <eslOK> on success.
 * Return  <eslEOF> if we ran out of data in <sqfp>.
 * May throw an <eslEMEM> error.
 */
static int
nextchar(ESL_SQFILE *sqfp, char *ret_c)
{
  int status;

  if (! sqfp->is_linebased && sqfp->buf[sqfp->bpos] == '\n' && sqfp->linenumber != -1) sqfp->linenumber++;
  sqfp->bpos++;
  if (sqfp->nc == sqfp->bpos && (status = loadbuf(sqfp)) != eslOK) return status;
  *ret_c = sqfp->buf[sqfp->bpos];
  return eslOK;
}

/* seebuf()
 * 
 * Parse and validate the current buffer <sqfp->buf> from its current
 * position <sqfp->bpos> until either the buffer ends (we run out of
 * characters) or the sequence data ends (we see whatever character
 * indicates EOD in this format) or we've seen <maxn> residues. If
 * <maxn> is passed as -1, parse the entire buffer, without a residue
 * limit.
 *
 * If <sq> is non-NULL, append the residues to <sq>; <maxn> must not
 * be -1, and the caller must have allocated room in <sq> for <maxn>
 * more residues. <sq->seq|dsq> isn't terminated here. If <sq> is
 * NULL, residues are only counted. <sqfp->inmap> maps input chars to
 * the residue codes we store, in either text or digital mode.
 *
 * There are three possible outcomes:
 *   <eslOK>:      The buffer is all residues that belong to the current
 *                 seq we're parsing (or chars we can ignore), at least
 *                 up to the <maxn> residue limit (if present).
 *                 <sqfp->bpos> is just past the last char we parsed:
 *                 <sqfp->nc> if we reached the end of the buffer.
 *   <eslEOD>:     Part of the buffer may be residues, but the current sequence
 *                 ends in this buffer (before <maxn> was reached).
 *                 <sqfp->bpos> is on the EOD signal (the next '>', in
 *                 FASTA files), so the next read will pick up there.
 *   <eslEFORMAT>: Somewhere before we reached the end of the buffer or
 *                 the sequence record, we saw an illegal character.
 *                 <sqfp->errbuf> contains informative message about the
 *                 format error.
 *
 * On <eslOK> and <eslEOD>, <*opt_nres> is the number of residues we saw.
 *
 * seebuf() also handles linenumber and SSI bookkeeping in
 * <sqfp>. Every newline character seen increments <linenumber> (thus,
 * on EFORMAT return, linenumber is set to the line on which the bad
 * char occurred). <curbpl>,<currpl>,<prvbpl>,<prvrpl> keep track of # of bytes,
 * residues on the current,prev line; they keep state across calls to seebuf().
 * <bpl>,<rpl> are tracking whether there's a constant number of
 * bytes/residues per line; these are either -1 for "not set yet", 0
 * for "no, not constant", or a number > 0. Because of this bookkeeping, it's important
 * to make sure that <seebuf()> never counts the same byte twice. It
 * advances <sqfp->bpos> past each byte it counts.
 */
static int
seebuf(ESL_SQFILE *sqfp, ESL_SQ *sq, int64_t maxn, int64_t *opt_nres)
{
  const ESL_DSQ *inmap   = sqfp->inmap;
  const char    *buf     = sqfp->buf; // local copies help the compiler optimize the residue loops
  ESL_DSQ       *dst     = NULL;      // if <sq>, where its new residues go. Text chars are 0..127 too, so one copy loop does both modes.
  ESL_DSQ       *d       = NULL;
  int64_t        bpos;
  int64_t        runstart;
  int64_t        runend;
  int64_t        nres    = 0;
  int64_t        nres2   = 0;         // an optimization for determining lastrpl from nres, without incrementing lastrpl on every char
  int64_t        lasteol;
  int            sym;
  ESL_DSQ        x;
  int            status  = eslOK;

  ESL_DASSERT1(( sq == NULL || maxn >= 0 ));
  if (sq != NULL) dst = (sq->dsq != NULL ? sq->dsq + sq->n + 1 : (ESL_DSQ *) sq->seq + sq->n);

  lasteol = sqfp->bpos - 1;
  if (maxn == -1) maxn = sqfp->nc; /* makes for a more efficient test. nc is a guaranteed upper bound on nres */

  for (bpos = sqfp->bpos; nres < maxn && bpos < sqfp->nc; bpos++)
    {
      sym = (unsigned char) buf[bpos];
      if (sym > 127) ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "non-ASCII character %c in sequence", sym);
      x   = inmap[sym];

      if (x <= 127)
        { /* A run of residues, the common case. Count (and maybe copy)
           * them in a tight loop, leaving <bpos> on the last one. The
           * run stops before <runend>: the buffer end, or <maxn>
           * residues. (sym | x) > 127 is one test for a non-ASCII
           * byte or a non-residue; the outer loop deals with it.
           */
          runstart = bpos;
          runend   = ESL_MIN(sqfp->nc, bpos + (maxn - nres));
          if (dst)
            {
              d  = dst + nres;
              *d = x;
              while (bpos+1 < runend)
                {
                  sym = (unsigned char) buf[bpos+1];
                  x   = inmap[sym & 127];
                  if ((sym | x) > 127) break;
                  *(++d) = x;
                  bpos++;
                }
              nres = d - dst + 1;
            }
          else
            {
              while (bpos+1 < runend)
                {
                  sym = (unsigned char) buf[bpos+1];
                  if ((sym | inmap[sym & 127]) > 127) break;
                  bpos++;
                }
              nres += bpos - runstart + 1;
            }
        }
      else if (x == eslDSQ_EOL)
        {
          if (sqfp->curbpl != -1) sqfp->curbpl += bpos - lasteol;
          if (sqfp->currpl != -1) sqfp->currpl += nres - nres2;
          nres2        += nres - nres2;

          /* If bpl/rpl are set, then nonterminal seq lines must match
           * them exactly, and terminal seq lines must fit within
           * them. We may not know bpl/rpl yet when we see a terminal
           * seq line (first sequence record(s) may have only one line
           * of sequence), so track maxima over all seq lines.
           */
          if (sqfp->curbpl                 > sqfp->maxbpl) sqfp->maxbpl = sqfp->curbpl;
          if (sqfp->currpl                 > sqfp->maxrpl) sqfp->maxrpl = sqfp->currpl;
          if (sqfp->curbpl - sqfp->currpl > sqfp->maxgap) sqfp->maxgap = sqfp->curbpl - sqfp->currpl;

          if (sqfp->rpl != 0 && sqfp->prvrpl != -1) {
            if      (sqfp->rpl    == -1)         sqfp->rpl = sqfp->prvrpl; /* init  */
            else if (sqfp->prvrpl != sqfp->rpl) sqfp->rpl = 0;             /* inval */
          }
          if (sqfp->bpl != 0 && sqfp->prvbpl != -1) {
            if      (sqfp->bpl    == -1)         sqfp->bpl = sqfp->prvbpl; /* init  */
            else if (sqfp->prvbpl != sqfp->bpl) sqfp->bpl = 0;             /* inval */
          }

          if (sqfp->rpl > 0 && sqfp->maxrpl > sqfp->rpl) sqfp->rpl = 0;   /* inval: some line is longer than rpl */
          if (sqfp->bpl > 0 && sqfp->maxbpl > sqfp->bpl) sqfp->bpl = 0;   /* inval: some line is longer than bpl */
          if (sqfp->bpl > 0 && sqfp->bpl == sqfp->rpl+1 && sqfp->maxgap > 1)  sqfp->bpl = 0;   /* inval: bpl==rpl+1 implies residue resolution, but some line has extra nonresidue bytes */

          sqfp->prvbpl  = sqfp->curbpl;
          sqfp->prvrpl  = sqfp->currpl;
          sqfp->curbpl  = 0;
          sqfp->currpl  = 0;
          lasteol       = bpos;
          if (sqfp->linenumber != -1) sqfp->linenumber++;
        }
      else if (x == eslDSQ_ILLEGAL) { sqfp->bpos = bpos; ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "illegal character %c", sym); }  // bpos on the bad char, for the error's byte offset
      else if (x == eslDSQ_EOD)     { status = eslEOD; break; }
      else if (x != eslDSQ_IGNORED) ESL_FAIL(eslEFORMAT, sqfp->errbuf, "inmap corruption?");
    }

  if (sqfp->curbpl != -1) sqfp->curbpl += bpos - lasteol - 1;
  if (sqfp->currpl != -1) sqfp->currpl += nres - nres2;

  /* Watch out for a final line with no EOL.
   * This may also be a partial line on a buffer boundary, but that's ok;
   * curbpl/currpl can be underestimated for this line and we won't invalidate bpl/rpl indexing.
   * The +1 in maxgap is for the EOL that we didn't see (yet, or if EOF, ever).
   */
  if (sqfp->curbpl != -1) {
    if (sqfp->curbpl                     > sqfp->maxbpl) sqfp->maxbpl = sqfp->curbpl;
    if (sqfp->currpl                     > sqfp->maxrpl) sqfp->maxrpl = sqfp->currpl;
    if (sqfp->curbpl - sqfp->currpl + 1  > sqfp->maxgap) sqfp->maxgap = sqfp->curbpl - sqfp->currpl + 1;
  }
  if (sqfp->rpl > 0 && sqfp->maxrpl > sqfp->rpl) sqfp->rpl = 0;
  if (sqfp->bpl > 0 && sqfp->maxbpl > sqfp->bpl) sqfp->bpl = 0;
  if (sqfp->bpl > 0 && sqfp->bpl == sqfp->rpl+1 && sqfp->maxgap > 1) sqfp->bpl = 0;

  if (sq != NULL) sq->n += nres;
  sqfp->bpos = bpos;
  if (opt_nres != NULL) *opt_nres = nres;
  return status;
}

/* skip_whitespace()
 * Skip forward over whitespace, and over characters that the format
 * ignores in sequence data (such as the coordinates at the end of
 * each EMBL sequence line), until one of three conditions is met:
 *
 * (1) end of the sequence record (a character indicating
 *     the end of the record); set sqfp->bpos to that
 *     character, and return eslEOD;
 * (2) any other character, such as a residue in the current
 *     sequence; set sqfp->bpos to that character's position,
 *     and return eslOK;
 * (3) end of file;  return eslEOF.
 *
 */
static int
skip_whitespace(ESL_SQFILE *sqfp)
{
  int c;
  ESL_DSQ x;

  if (sqfp->nc == 0) return eslEOF;

  /* if at end of buffer, reload it */
  if (sqfp->bpos == sqfp->nc)
    if (loadbuf(sqfp) == eslEOF) return eslEOF;

  c = (int) sqfp->buf[sqfp->bpos];
  x  = sqfp->inmap[c];

  while ( isspace(c) || x == eslDSQ_IGNORED ) {
    if (c == '\n' && ! sqfp->is_linebased && sqfp->linenumber != -1) sqfp->linenumber++;  // in line-based mode, loadbuf() counts lines
    sqfp->bpos++;

    /* if at end of buffer, reload it */
    if (sqfp->bpos == sqfp->nc)
      if ( loadbuf(sqfp) == eslEOF) return eslEOF;

    c = (int) sqfp->buf[sqfp->bpos];
    x  = sqfp->inmap[c];
  }
  if (x == eslDSQ_EOD) return eslEOD;
  return eslOK;
}

/* burn_window_eod()
 * Used by long-target ReadBlock() when it has read the last window of
 * a sequence, and <sqfp> is at the end of its record: make the
 * ReadWindow() call that returns <eslEOD>, using scratch <tmpsq>, so
 * the end of the record is parsed (the format's parse_end(), which for
 * example consumes EMBL's // line) and <sqfp> is left ready for the
 * next record, as after a serial ReadWindow() read. <start> is the
 * start of the sequence's last window (nonzero), so that ReadWindow()
 * continues the sequence rather than starting a new one; <W> is any
 * window size.
 *
 * Returns <eslOK> on success; <eslEFORMAT> on a parse error at the end
 * of the record.
 *
 * Throws <eslEINCONCEIVABLE> if there are residues left in the
 * sequence after all.
 */
static int
burn_window_eod(ESL_SQFILE *sqfp, ESL_SQ *tmpsq, int64_t start, int W)
{
  int status;

  esl_sq_Reuse(tmpsq);
  tmpsq->start = start;
  tmpsq->C     = 0;
  status = esl_sqfile_ReadWindow(sqfp, 0, W, tmpsq);
  if (status == eslOK) ESL_EXCEPTION(eslEINCONCEIVABLE, "expected the end of a sequence record, found more residues");
  return (status == eslEOD ? eslOK : status);
}



/* read_seq()
 *
 * Read the sequence data of the current record into <sq>, after its
 * header has been parsed, then parse the end of the record. Terminate
 * <sq->seq|dsq> and set its coords. Used by esl_sqfile_Read() and
 * esl_sqfile_Parse().
 *
 * <sq> grows by doubling as needed. <seebuf()> stops when <sq> is
 * full, possibly in the middle of the buffer; we grow <sq> and continue.
 *
 * Returns <eslOK> on success.
 * Returns <eslEFORMAT> on a parse error, with a message in <sqfp->errbuf>.
 * Throws <eslEMEM> on allocation failure.
 */
static int
read_seq(ESL_SQFILE *sqfp, ESL_SQ *sq)
{
  int64_t n;
  int     status;

  do {
    /* salloc-2: digital mode has a sentinel at each end. (Text mode needs only -1.) */
    if (sq->n >= sq->salloc-2 && (status = esl_sq_GrowTo(sq, 2 * sq->salloc)) != eslOK) return status;
    if ((status = seebuf(sqfp, sq, sq->salloc-2 - sq->n, &n)) == eslEFORMAT) return status;
    sqfp->L  += n;
    sq->eoff  = sqfp->boff + sqfp->bpos - 1;
    if (status == eslEOD) break;
  } while (sqfp->bpos < sqfp->nc || (status = loadbuf(sqfp)) == eslOK);   // bpos < nc: <sq> filled up mid-buffer

  if (status == eslEOF)
    {
      if (! sqfp->eof_is_ok) ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "Unexpected EOF; file truncated?");
      if ((status = sqfp->parse_end(sqfp, sq)) != eslOK) return status;
    }
  else if (status == eslEOD)
    {
      if ((status = sqfp->parse_end(sqfp, sq)) != eslOK) return status;
    }
  else if (status != eslOK) return status;

  if (sq->dsq != NULL) sq->dsq[sq->n+1] = eslDSQ_SENTINEL;
  else                 sq->seq[sq->n] = '\0';
  sq->start = 1;
  sq->end   = sq->n;
  sq->C     = 0;
  sq->W     = sq->n;
  sq->L     = sq->n;
  return eslOK;
}


/* read_nres()
 * Read the next <nres> residues from <sqfp> after skipping <nskip> residues, then stop.
 * 
 * Returns <eslOK> and <0 < *ret_actual_nres <= nres> if it succeeded, and
 *                 there's more residues in the current seq record.
 * Returns <eslEOD> and <*ret_actual_nres == 0> if no more residues are
 *                 seen in the sequence record. 
 * 
 * Even on <eslEOD>, the <dsq/seq> is appropriately terminated here,
 * and <sq->n> is left the way it was (no new residues added - but there
 * may have been saved context C from a previous window).
 *
 * Returns <eslEFORMAT> on any parsing problem, and <sqfp->errbuf> is set.
 *
 * On <eslOK>, sqfp->bpos is positioned on the next character past the last residue we store;
 * on <eslEOD>, sqfp->bpos is positioned for reading the next sequence.
 * 
 * FetchSubseq() uses this with <nskip>, <nres>, and expects an
 * <eslOK> with <*opt_actual_nres = nres>. On <EOD>, or if fewer than
 * <nres> residues are obtained, the coords must've been screwed up,
 * because we didn't read the whole subseq we asked for.
 *
 * ReadWindow() on forward strand uses this with <nskip=0>, <nres=W>.
 * The last window might normally return <eslEOD> with
 * <*ret_actual_nres == 0>, and now <sqfp->bpos> is positioned at the
 * start of the next sequence on <EOD>, and at the next residue on
 * <OK>.
 * 
 * ReadWindow() in reverse complement acts like a subseq fetch.
 * 
 */
static int
read_nres(ESL_SQFILE *sqfp, ESL_SQ *sq, int64_t nskip, int64_t nres, int64_t *opt_actual_nres)
{
  int64_t n;
  int64_t actual_nres = 0;
  int     status      = eslOK;

  /* Skip <nskip> residues */
  while (nskip > 0)
    {
      if (sqfp->bpos == sqfp->nc && (status = loadbuf(sqfp)) != eslOK) break;   // EOF, EMEM
      if ((status = seebuf(sqfp, NULL, nskip, &n)) == eslEFORMAT) return status;
      nskip -= n;
      if (status == eslEOD) break;
    }
  if (nskip > 0)
    {
      if (status == eslEOF && ! sqfp->eof_is_ok) ESL_FAIL(eslEFORMAT, sqfp->errbuf, "Premature EOF before end of seq record");
      if (status == eslEOF || status == eslEOD)  ESL_EXCEPTION(eslECORRUPT, "premature EOD while trying to skip residues");
      return status;
    }

  /* Read up to <nres> residues into <sq> */
  while (actual_nres < nres)
    {
      if (sqfp->bpos == sqfp->nc && (status = loadbuf(sqfp)) != eslOK) break;   // EOF, EMEM
      if ((status = seebuf(sqfp, sq, nres - actual_nres, &n)) == eslEFORMAT) return status;
      actual_nres += n;
      if (status == eslEOD) break;
    }
  if      (status == eslEOF) { if (! sqfp->eof_is_ok) ESL_FAIL(eslEFORMAT, sqfp->errbuf, "Premature EOF before end of seq record"); }
  else if (status != eslOK && status != eslEOD) return status;

  if (sq->dsq != NULL) sq->dsq[sq->n+1] = eslDSQ_SENTINEL;
  else                 sq->seq[sq->n]   = '\0';

  if (opt_actual_nres != NULL) *opt_actual_nres = actual_nres;
  return (actual_nres == 0 ? eslEOD : eslOK);
}


/* check_sq_mode()
 * An <sq> we read into must match the text/digital mode of <sqfp>,
 * and in digital mode, its alphabet type.
 *
 * Returns <eslOK> if they match.
 * Throws <eslEINVAL> if they don't.
 */
static int
check_sq_mode(const ESL_SQFILE *sqfp, const ESL_SQ *sq)
{
  if (  sqfp->do_digital && sq->dsq == NULL) ESL_EXCEPTION(eslEINVAL, "can't read into a text mode sq from a digital mode sqfile");
  if (! sqfp->do_digital && sq->dsq != NULL) ESL_EXCEPTION(eslEINVAL, "can't read into a digital sq from a text mode sqfile");
  if (  sqfp->do_digital && sq->abc->type != sqfp->abc->type) ESL_EXCEPTION(eslEINVAL, "sq and sqfile have different alphabet types");
  return eslOK;
}

/* convert_sq_to_msa()
 * 
 * Given a <sq>, create and return an "MSA" through <ret_msa>, which
 * contains only the single unaligned sequence. <sq> is 
 * not affected in any way. This is only to convert from the SQ
 * object to an MSA object for the purpose of writing SQ in an MSA format
 * file format.
 * 
 * Returns <eslOK> on success, and <*ret_msa> points to
 * a new "alignment".
 * 
 * Throws <eslEMEM> on allocation error, and <*ret_msa> is NULL.
 */
static int
convert_sq_to_msa(ESL_SQ *sq, ESL_MSA **ret_msa)
{
  ESL_MSA *msa;
  int      x;        /* counter for extra-residue markups */
  int      status;

  if (sq->dsq != NULL) 
    { 
      if ((msa = esl_msa_CreateDigital(sq->abc, 1, sq->n)) == NULL) { status = eslEMEM; goto ERROR; }
    } 
  else if ((msa = esl_msa_Create(1, sq->n)) == NULL) { status = eslEMEM; goto ERROR; }

  if ((status = esl_strdup(sq->name, -1, &(msa->sqname[0]))) != eslOK) goto ERROR;
  
  if (*sq->acc != '\0')
    {
      ESL_ALLOC(msa->sqacc, sizeof(char *) * 1);
      if ((status = esl_strdup(sq->acc, -1, &(msa->sqacc[0]))) != eslOK) goto ERROR;
    }
  if (*sq->desc != '\0')
    {
      ESL_ALLOC(msa->sqdesc, sizeof(char *) * 1);
      if ((status = esl_strdup(sq->desc, -1, &(msa->sqdesc[0]))) != eslOK) goto ERROR;
    }

  if (sq->dsq != NULL) esl_dsq_Copy(sq->dsq, sq->n, msa->ax[0]);
  else                 strcpy(msa->aseq[0], sq->seq);
  
  if (sq->ss != NULL)
    {
      ESL_ALLOC(msa->ss, sizeof(char *) * 1);

      if (sq->dsq != NULL) {	/* sq->ss is 1..L in digital mode; but msa->ss is always 0..L-1 */
	if      ((status = esl_strdup(sq->ss+1, -1, &(msa->ss[0]))) != eslOK) goto ERROR;
      } else if ((status = esl_strdup(sq->ss,   -1, &(msa->ss[0]))) != eslOK) goto ERROR;     	
    }

  if (sq->nxr > 0) {
    msa->ngr = sq->nxr;
    ESL_ALLOC(msa->gr,     sizeof(char **) * msa->ngr);    
    ESL_ALLOC(msa->gr_tag, sizeof(char  *) * msa->ngr);

    for (x = 0; x < msa->ngr; x ++) {
      ESL_ALLOC(msa->gr[x],     sizeof(char *));  
      ESL_ALLOC(msa->gr_tag[x], sizeof(char));
   
      if (sq->dsq != NULL) {	/* sq->xr is 1..L in digital mode; but msa->gr is always 0..L-1 */
        if      ((status = esl_strdup(sq->xr[x]+1, -1, &(msa->gr[x][0]))) != eslOK) goto ERROR;
      } else if ((status = esl_strdup(sq->xr[x],   -1, &(msa->gr[x][0]))) != eslOK) goto ERROR;     	

      if ((status = esl_strdup(sq->xr_tag[x], -1, &(msa->gr_tag[x]))) != eslOK) goto ERROR;     	  
    }
  }

  msa->alen = sq->n;
  msa->nseq = 1;
  *ret_msa = msa;
  return eslOK;

 ERROR:
  esl_msa_Destroy(msa);
  *ret_msa = NULL;
  return status;
}

/* parse_taxid()
 *
 * Parse an NCBI taxonomy id that follows <prefix> in line <s>: for
 * example, "NCBI_TaxID=" in a UniProt OX line, or "/db_xref=\"taxon:"
 * in the source feature of an EMBL or GenBank feature table. Used by
 * header_embl(), header_uniprot(), and header_genbank().
 *
 * Returns <eslOK> if <prefix> is found and followed by a number, and
 * <*ret_taxid> is set. Returns <eslEOD> if not, and <*ret_taxid> is
 * unchanged. Returns <eslEFORMAT> if the number is too large for an
 * <int32_t>, and <*ret_taxid> is unchanged.
 */
static int
parse_taxid(const char *s, const char *prefix, int32_t *ret_taxid)
{
  int64_t taxid = 0;
  int     n;

  if ((s = strstr(s, prefix)) == NULL) return eslEOD;
  s += strlen(prefix);
  for (n = 0; isdigit((int) s[n]); n++)
    if ((taxid = 10 * taxid + (s[n] - '0')) > INT32_MAX) return eslEFORMAT;
  if (n == 0) return eslEOD;

  *ret_taxid = (int32_t) taxid;
  return eslOK;
}

/* sqfile_errmsg()
 *
 * Format a parse error message into <sqfp->errbuf>, printf()-style,
 * followed by where the error is: " at line: <n>" if
 * <sqfp->linenumber> is known, else " at byte offset: <n>", the
 * 0-based offset of the parser's current position in the input. The
 * line number is unknown (-1) after repositioning with
 * esl_sqfile_Position() anywhere but the start of the input, and in
 * a chunk parser for any chunk but the first (see
 * esl_sqfile_ReadChunk()).
 *
 * Used by the ESL_SQFILE_FAIL() and ESL_SQFILE_XFAIL() macros. Calls
 * esl_fail(), like ESL_FAIL() does, so a debugging breakpoint in
 * esl_fail() works here too.
 */
static void
sqfile_errmsg(ESL_SQFILE *sqfp, const char *format, ...)
{
  char    msg[eslERRBUFSIZE];
  va_list ap;

  va_start(ap, format);
  vsnprintf(msg, eslERRBUFSIZE, format, ap);
  va_end(ap);

  if (sqfp->linenumber > 0) esl_fail(sqfp->errbuf, "%s at line: %" PRId64,        msg, sqfp->linenumber);
  else                      esl_fail(sqfp->errbuf, "%s at byte offset: %" PRId64, msg, (int64_t) (sqfp->boff + sqfp->bpos));
}
/*-------- end, internal functions (all formats)  ---------------*/


/*****************************************************************
 * 10. Internal functions (chunked parallel input)
 *****************************************************************/

/* chunk_grow()
 * Make sure <chu> has room for at least <nmin> bytes, reallocating
 * by doubling if needed. The contents of <chu->mem> are preserved.
 * Returns <eslOK> on success. Throws <eslEMEM> on allocation failure.
 */
static int
chunk_grow(ESL_SQFILE_CHUNK *chu, int64_t nmin)
{
  int64_t newalloc;
  int     status;

  if (nmin > chu->nalloc)
    {
      newalloc = ESL_MAX(nmin, 2 * chu->nalloc);
      ESL_REALLOC(chu->mem, newalloc);
      chu->nalloc = newalloc;
    }
  return eslOK;

 ERROR:
  return status;
}

/* chunk_append()
 * Append <n> bytes from <s> to the raw input in <chu>.
 * Returns <eslOK> on success. Throws <eslEMEM> on allocation failure.
 */
static int
chunk_append(ESL_SQFILE_CHUNK *chu, const char *s, int64_t n)
{
  int status;

  if ((status = chunk_grow(chu, chu->n + n)) != eslOK) return status;
  memcpy(chu->mem + chu->n, s, n);
  chu->n += n;
  return eslOK;
}
/*------ end, internal functions, chunked parallel input --------*/




/*****************************************************************
 * 11. Internal functions (FASTA)
 *****************************************************************/

static void
config_fasta(ESL_SQFILE *sqfp)
{
  sqfp->is_linebased = FALSE;
  sqfp->eof_is_ok    = TRUE;
  sqfp->parse_header = &header_fasta;
  sqfp->parse_end    = &end_fasta;
  sqfp->recstart     = ">";
}

static void
inmap_fasta(ESL_SQFILE *sqfp, const ESL_DSQ *abc_inmap)
{
  int x;

  if (abc_inmap != NULL) {
    for (x = 0; x < 128; x++) sqfp->inmap[x] = abc_inmap[x];
    sqfp->inmap['-']  = eslDSQ_ILLEGAL;                      // don't let the abc_inmap map the gap char; this is an ungapped file format
  } else {
    for (x =  0;  x < 128;  x++) sqfp->inmap[x] = eslDSQ_ILLEGAL;
    for (x = 'A'; x <= 'Z'; x++) sqfp->inmap[x] = x;
    for (x = 'a'; x <= 'z'; x++) sqfp->inmap[x] = x;
  }
  sqfp->inmap['*']  = (abc_inmap ? abc_inmap['*'] : '*');  // accept * as a nonresidue/stop codon character
  sqfp->inmap[' ']  = eslDSQ_IGNORED;
  sqfp->inmap['\t'] = eslDSQ_IGNORED;
  sqfp->inmap['\r'] = eslDSQ_IGNORED;/* DOS eol compatibility */
  sqfp->inmap['\n'] = eslDSQ_EOL;
  sqfp->inmap['>']  = eslDSQ_EOD;
  /* \n is special - fasta reader detects it as an eol */
}


/* header_fasta()
 * 
 * sqfp->buf[sqfp->bpos] is sitting at the start of a FASTA record, or
 * at a space before it (in which case we'll advance, skipping whitespace,
 * until a > is reached).
 *
 * Any lines before the first sequence record that start with ; are
 * skipped too. Bill Pearson's original FASTA format allowed leading
 * comments, and now they're coming back in vogue, as requested by the
 * FAIR Header Reference (FHR) standard for storing metadata in FASTA.
 *
 * Parse the header line, storing name and description in <sq>.
 *
 * On success, returns <eslOK> and:
 *    sq->name contains sequence name (and may have been reallocated, changing sq->nalloc)
 *    sq->desc contains description line (and may have been reallocated, changing sq->dalloc)
 *    sq->roff has been set to the record offset
 *    sq->doff has been set to the data offset (start of sequence line)
 *    sqfp->buf[sqfp->bpos] is sitting at the start of the seq line.
 *    sqfp->currpl,curbpl set to 0, to start bookkeeping data line lengths 
 *
 * If no more seqs are found in the file, returns <eslEOF>.
 * On parse failure, return <eslEFORMAT>, leaves as mesg in sqfp->errbuf.
 *    
 * May also throw <eslEMEM> on allocation errors.
 */
static int
header_fasta(ESL_SQFILE *sqfp, ESL_SQ *sq)
{
  char        c;
  int         status = eslOK;
  void       *tmp    = NULL;
  const char *s      = NULL;
  const char *p      = NULL;
  int         pos;
  int         n, nmax;

  /* make sure there are characters in the buffer */
  if (sqfp->nc == sqfp->bpos && (status = loadbuf(sqfp)) != eslOK) return status;

  /* Skip space (including \n), and comment lines starting with ;. A
   * comment line is skipped up to its \n, which is then skipped as
   * space (and counted by nextchar()).
   */
  c =  sqfp->buf[sqfp->bpos];
  while (status == eslOK && (isspace(c) || c == ';'))
    {
      if (c == ';') { while (status == eslOK && c != '\n') status = nextchar(sqfp, &c); }
      else          status = nextchar(sqfp, &c);
    }

  if (status == eslEOF) return eslEOF;

  if (status == eslOK && c == '>') {    /* accept the > */
    sq->roff = sqfp->boff + sqfp->bpos; /* store SSI record offset */
    status = nextchar(sqfp, &c);
  } else if (c != '>') ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "unexpected char %c; expected FASTA to start with >", c);
  
  while (status == eslOK && (c == '\t' || c == ' ')) status = nextchar(sqfp, &c); /* skip space */

  /* Store the name (space delimited). Copy runs of name chars from
   * the buffer, with <n> chars (starting with <c>) at a time, up to the end
   * of the buffer or of the allocation.
   */
  pos = 0;
  while (status == eslOK && ! isspace(c))
    {
      nmax = ESL_MIN(sqfp->nc - sqfp->bpos, sq->nalloc-1 - pos);
      for (n = 1; n < nmax && ! isspace((unsigned char) sqfp->buf[sqfp->bpos + n]); n++) ;
      memcpy(sq->name + pos, sqfp->buf + sqfp->bpos, n);
      pos        += n;
      sqfp->bpos += n-1;
      if (pos == sq->nalloc-1) { ESL_RALLOC(sq->name, tmp, sq->nalloc*2); sq->nalloc*=2; }
      status = nextchar(sqfp, &c);
    }
  if (pos == 0) ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "no FASTA name found");
  sq->name[pos] = '\0';
  
  while (status == eslOK &&  (c == '\t' || c == ' ')) status = nextchar(sqfp, &c);   /* skip space */

  /* Store the description (end-of-line delimited) */
  /* Patched to deal with NCBI NR desclines: delimit by ctrl-A (0x01) too. [SRE:H1/82] */
  /* Like the name, copied in runs of <n> chars. */
  pos = 0;
  while (status == eslOK && c != '\n' && c != '\r' && c != 1)
    {
      s = sqfp->buf + sqfp->bpos;
      n = ESL_MIN(sqfp->nc - sqfp->bpos, sq->dalloc-1 - pos);
      if ((p = memchr(s, '\n', n)) != NULL) n = p - s;
      if ((p = memchr(s, '\r', n)) != NULL) n = p - s;
      if ((p = memchr(s, 1,    n)) != NULL) n = p - s;
      memcpy(sq->desc + pos, s, n);
      pos        += n;
      sqfp->bpos += n-1;
      if (pos == sq->dalloc-1) { ESL_RALLOC(sq->desc, tmp, sq->dalloc*2); sq->dalloc*= 2; }
      status = nextchar(sqfp, &c);
    }
  sq->desc[pos] = '\0';

  /* Because of the NCBI NR patch, c might be0x01 ctrl-A now; skip to eol. 
   * (TODO: I'm worried about the efficiency of this nextchar() stuff. Revisit.)
   */
  while (status == eslOK && c != '\n' && c != '\r') 
    status = nextchar(sqfp, &c);
  sq->hoff = sqfp->boff + sqfp->bpos;
  
  /* Skip past the eol (\n or \r\n), and any blank lines after it.
   * A \r that isn't followed by \n is an old Mac (\r only) eol,
   * which we don't support.
   */
  while (status == eslOK && (c == '\n' || c == '\r'))
    {
      if (c == '\r')
        {
          status = nextchar(sqfp, &c);
          if (status == eslEOF || (status == eslOK && c != '\n'))
            ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "\\r not followed by \\n; old Mac line endings (\\r only) aren't supported");
          if (status != eslOK) break;
        }
      status = nextchar(sqfp, &c);
    }
  if (status != eslOK && status != eslEOF) ESL_FAIL(eslEFORMAT, sqfp->errbuf, "Unexpected failure in parsing FASTA name/description line");
  /* Edge case: if the last sequence in the file is L=0, no residues, we are EOF now, not OK; but we'll return OK because we parsed the header line */

  sq->doff = sqfp->boff + sqfp->bpos;
  sqfp->prvrpl = sqfp->prvbpl = -1;
  sqfp->currpl = sqfp->curbpl = 0;
  return eslOK;

 ERROR:
  return status;/* eslEMEM, from failed realloc */
}

static int 
end_fasta(ESL_SQFILE *sqfp, ESL_SQ *sq)
{
  if (sqfp->bpos < sqfp->nc) {
    if (sqfp->buf[sqfp->bpos] != '>') ESL_FAIL(eslEFORMAT, sqfp->errbuf, "Whoops, FASTA reader is corrupted");
    sq->eoff = sqfp->boff + sqfp->bpos - 1; /* this puts eoff at the last \n */
  } /* else, EOF, and we don't have to do anything. */
  return eslOK;
}
/*-------------- end, internal functions (FASTA) ----------------*/



/*****************************************************************
 * 12. Internal functions (EMBL)
 *****************************************************************/ 
/* EMBL flat file sequence format.
 *    https://ena-docs.readthedocs.io/en/latest/submit/fileprep/sequence-flatfile.html
 *    https://ena-docs.readthedocs.io/en/latest/submit/fileprep/flat-file-example.html
 *
 * Easel's "embl" parser parses the lowest common denominator between
 * the European Nucleotide Archive (ENA) DNA sequence database
 * and UniProtKB protein sequence database flat files.
 *
 * Easel's "uniprot" parser specifically parses UniProtKB formats, and
 * constructs sequence names and sequence descriptions exactly as
 * UniProtKB does it when they convert their flat files to FASTA
 * format. See the following section for UniProt-specific parsing
 * functions.
 *
 * The two formats share inmap_embl() and end_embl().
 */
static void
config_embl(ESL_SQFILE *sqfp)
{
  sqfp->is_linebased      = TRUE;
  sqfp->eof_is_ok         = FALSE;/* records end with // */
  sqfp->parse_header      = &header_embl;
  sqfp->parse_end         = &end_embl;
  sqfp->recstart          = "ID   ";
}

static void
inmap_embl(ESL_SQFILE *sqfp, const ESL_DSQ *abc_inmap)
{
  int x;

  if (abc_inmap != NULL) {
    for (x = 0; x < 128; x++) sqfp->inmap[x] = abc_inmap[x];
    sqfp->inmap['-']  = eslDSQ_ILLEGAL;                      // don't let the abc_inmap map the gap char; this is an ungapped file format
  } else {
    for (x =  0;  x < 128;  x++) sqfp->inmap[x] = eslDSQ_ILLEGAL;
    for (x = 'A'; x <= 'Z'; x++) sqfp->inmap[x] = x;
    for (x = 'a'; x <= 'z'; x++) sqfp->inmap[x] = x;
  }
  for (x = '0'; x <= '9'; x++)
    sqfp->inmap[x] = eslDSQ_IGNORED;    /* EMBL DNA sequence format puts coordinates after each line */
  sqfp->inmap['*']  = (abc_inmap ? abc_inmap['*'] : '*');  // accept * as a nonresidue/stop codon character
  sqfp->inmap[' ']  = eslDSQ_IGNORED;
  sqfp->inmap['\t'] = eslDSQ_IGNORED;
  sqfp->inmap['\n'] = eslDSQ_IGNORED;
  sqfp->inmap['\r'] = eslDSQ_IGNORED;  /* DOS eol compatibility */
  sqfp->inmap['/']  = eslDSQ_EOD;
}

/* header_embl()
 * 
 * Our parser must work on the common denominator of ENA DNA and
 * UniProtKB protein sequence files.
 *
 * sqfp->buf is the first (ID) line of the entry, or a blank line before
 * it (in which case we'll scan forwards skipping blank lines to find 
 * the ID line).
 * 
 * On success, returns <eslOK> and:
 *   sq->name  contains sequence name (and may have been reallocated, changing sq->nalloc)
 *   sq->acc   contains seq accession (and may have been reallocated, changing sq->aalloc)
 *   sq->desc  contains description line (and may have been reallocated, changing sq->dalloc)
 *   sq->tax_id is the NCBI taxonomy id, or -1 if none was found
 *   sq->roff  has been set to the record offset
 *   sq->doff  has been set to the data offset (start of sequence line)
 *   sqfp->buf is the first seq line.
 * 
 * If no more seqs are found in the file, returns <eslEOF>.
 * On parse failure, returns <eslEFORMAT>, leaves as mesg in sqfp->errbuf.
 * 
 * May also throw <eslEMEM> on allocation errors.
 */
static int
header_embl(ESL_SQFILE *sqfp, ESL_SQ *sq)
{
  char *s;
  char *tok;
  int   status;

  /* Find first line:
   * "Each entry must begin with an identification line (ID)..."
   * "The two-character line-type code that begins each line is always
   *  followed by three blanks..."
   */
  if (sqfp->nc == 0) return eslEOF;
  while (esl_str_IsBlank(sqfp->buf)) {
    if ((status = loadbuf(sqfp)) == eslEOF) return eslEOF; /* normal */
    else if (status != eslOK) return status; /* abnormal */
  } 

  /* ID line is defined as:
   *     ID   ENTRY_NAME DATA_CLASS; MOLECULE_TYPE; SEQUENCE_LENGTH.
   * We're only after the ENTRY_NAME.
   * Examples:
   *  ID   SNRPA_DROME    STANDARD;      PRT;   216 AA.
   *  ID   SNRPA_DROME             Reviewed;         216 AA.
   *  ID   X06347; SV 1; linear; mRNA; STD; HUM; 1209 BP.
   */
  if (strncmp(sqfp->buf, "ID   ", 5) != 0) ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "failed to find ID line");
  
  s = sqfp->buf+5;
  if ( esl_strtok(&s, " ;", &tok) != eslOK)
    ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "failed to parse name on ID line");
  if ((status = esl_sq_SetName(sq, tok)) != eslOK) return status;
  sq->roff = sqfp->boff;/* record the offset of the ID line */
  
  /* Look for SQ line; parsing optional info as we go.
   */
  do {
    if ( loadbuf(sqfp) != eslOK) ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "failed to find SQ line");

    /* "The format of the AC line is:
     *    AC   AC_number_1;[ AC_number_2;]...[ AC_number_N;]
     *  Researchers who wish to cite entries in their publications
     *  should always cite the first accession number. This is
     *  commonly referred to as the 'primary accession
     *  number'."
     *  
     *  Examples:
     *   AC   P43332; Q9W4D7;
     *   AC   X06347;
     *   
     *  Note that Easel only stores primary accessions.
     *  Because there can be more than one accession line, we check to 
     *  see if the accession is already set before storing a line.
     */
    if (strncmp(sqfp->buf, "AC   ", 5) == 0 && sq->acc[0] == '\0')
      {
        s = sqfp->buf+5;
        if ( esl_strtok(&s, ";", &tok) != eslOK)
          ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "failed to parse accession on AC line");
        if ((status = esl_sq_SetAccession(sq, tok)) != eslOK) return status;
      }

    /* "The format of the DE line is:
     *    DE   Description.
     * ...In cases where more than one DE line is required, the text is
     * only divided between words and only the last DE line is
     * terminated by a period."
     * 
     * Examples:
     *   DE   U1 small nuclear ribonucleoprotein A (U1 snRNP protein A) (U1-A) (Sex
     *   DE   determination protein snf).
     *   
     *   DE   Human mRNA for U1 small nuclear RNP-specific A protein
     *
     *   DE   RecName: Full=U1 small nuclear ribonucleoprotein A;
     *   DE            Short=U1 snRNP protein A;
     *   DE            Short=U1-A;
     *   DE   AltName: Full=Sex determination protein snf;
     *
     * We'll make no attempt to parse the structured UniProt description header,
     * for the moment.
     */
    if (strncmp(sqfp->buf, "DE   ", 5) == 0)
      {
        s = sqfp->buf+5;
        esl_strchop(s, sqfp->nc-5);
        if ((status = esl_sq_AppendDesc(sq, s)) != eslOK)
          ESL_SQFILE_FAIL(status, sqfp, "failed to parse description on DE line");
      }

    /* NCBI taxonomy id. UniProtKB has an OX line:
     *   OX   NCBI_TaxID=9606;
     *   OX   NCBI_TaxID=9606 {ECO:0000313|EMBL:BAJ67505.1};
     * EMBL (ENA) doesn't; it has a db_xref in the FT table's source feature:
     *   FT   source          1..1209
     *   FT                   /db_xref="taxon:9606"
     * We take the first one we see.
     */
    if (strncmp(sqfp->buf, "OX   ", 5) == 0 && sq->tax_id == -1 &&
        parse_taxid(sqfp->buf+5, "NCBI_TaxID=", &(sq->tax_id)) == eslEFORMAT)
      ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "NCBI taxid on OX line is too large");
    if (strncmp(sqfp->buf, "FT   ", 5) == 0 && sq->tax_id == -1 &&
        parse_taxid(sqfp->buf+5, "/db_xref=\"taxon:", &(sq->tax_id)) == eslEFORMAT)
      ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "NCBI taxid in FT db_xref is too large");

    /* UniProt: "The format of the SQ line is:
     *  SQ   SEQUENCE XXXX AA; XXXXX MW; XXXXXXXXXXXXXXXX CRC64;"
     * EMBL:    "The SQ (SeQuence header) line marks the beginning of 
     *           the sequence data and Gives a summary of its content. 
     *           An example is:
     *  SQ   Sequence 1859 BP; 609 A; 314 C; 355 G; 581 T; 0 other;"
     *  
     * We don't parse this line; we just look for it as the last line
     * before the sequence starts.
     */
  } while (strncmp(sqfp->buf, "SQ   ", 5) != 0);

  if (loadbuf(sqfp) != eslOK) ESL_FAIL(eslEFORMAT, sqfp->errbuf, "Failed to find any sequence");
  sq->hoff = sqfp->boff - 1;
  sq->doff = sqfp->boff;
  return eslOK;
}

static int
end_embl(ESL_SQFILE *sqfp, ESL_SQ *sq)
{
  int status;

  if (strncmp(sqfp->buf, "//", 2) != 0) ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "did not find // terminator at end of seq record");
  sq->eoff = sqfp->boff + sqfp->nc - 1;
  status = loadbuf(sqfp);
  if      (status == eslEOF) return eslOK; /* ok, actually. */
  else if (status == eslOK)  return eslOK;
  else                       return status;
}
/*-------------- end, internal functions (EMBL) -----------------*/



/*****************************************************************
 * 13. Internal functions (UniProt)
 *****************************************************************/

/* UniProtKB flatfiles (Swiss-Prot and TrEMBL .dat files).
 *    https://web.expasy.org/docs/userman.html
 *    https://www.uniprot.org/help/fasta-headers
 *
 * The Easel "uniprot" parser parses UniProtKB formats (SwissProt and
 * TrEMBL) in a specialized way that matches how UniProtKB itself
 * creates sequence name and description when they convert their flat
 * files to FASTA format. One reason we do this is so that `easel
 * reformat fasta` of a .dat file reproduces UniProt's own .fasta
 * file. For example:
 *
 *   >sp|P16650|TGB1_PVSP Movement and silencing protein TGBp1 OS=Potato virus S (strain Peruvian) OX=12170 GN=ORF2 PE=3 SV=1
 */
static void
config_uniprot(ESL_SQFILE *sqfp)
{
  sqfp->is_linebased      = TRUE;
  sqfp->eof_is_ok         = FALSE;   
  sqfp->parse_header      = &header_uniprot;
  sqfp->parse_end         = &end_embl;
  sqfp->recstart          = "ID   ";
}

/* header_uniprot()
 *
 * sqfp->buf is the first (ID) line of the entry, or a blank line before
 * it (in which case we'll scan forwards skipping blank lines to find
 * the ID line).
 *
 * The name is <db>|<acc>|<id>:
 *   <db>   "sp" or "tr", from the ID line's data class, "Reviewed" or
 *          "Unreviewed" (or, in old-format files, "STANDARD" or "PRELIMINARY")
 *   <acc>  primary accession: the first one on the first AC line
 *   <id>   entry name, from the ID line
 *
 * If there's no AC line (which may happen on older UniProt files),
 * the name is just <id>.
 *
 * The description is <protein name>[ (Fragment[s])] OS=<species> OX=<taxid>[ GN=<gene>] PE=<n> SV=<n>:
 *   <protein name>  first top-level DE "RecName: Full=", or if none, the first
 *                   "SubName: Full=" (TrEMBL). Top-level means not indented,
 *                   which skips the names in "Contains:" and "Includes:" sections.
 *                   " (Fragment)" or " (Fragments)" is added if a top-level DE
 *                   "Flags:" line says so. Old-format files don't have structured
 *                   DE lines, so if there's no RecName or SubName, we use the
 *                   DE lines verbatim, joined.
 *   OS=             scientific name, from the OS line(s); see uniprot_species()
 *   OX=             NCBI taxonomy id, from the OX line; also stored in <sq->tax_id>
 *   GN=             from the GN line(s) of the first gene; see uniprot_gene()
 *   PE=             protein existence level, from the PE line
 *   SV=             sequence version, from the "DT ..., sequence version <n>." line
 * Any field that's missing (as can happen in old-format files) is omitted.
 * Evidence tags {ECO:...} are removed everywhere.
 *
 * <sq->acc> is left empty, both because the accession is already in
 * the name, and because otherwise our FASTA writer would print it.
 * Thus an <sq> read from a UniProt .dat file is the same as one read
 * from UniProt's .fasta file.
 *
 * On success, returns <eslOK> and:
 *   sq->name  contains sequence name (and may have been reallocated, changing sq->nalloc)
 *   sq->desc  contains description line (and may have been reallocated, changing sq->dalloc)
 *   sq->tax_id is the NCBI taxonomy id, or -1 if there's no OX line
 *   sq->roff  has been set to the record offset
 *   sq->doff  has been set to the data offset (start of sequence line)
 *   sqfp->buf is the first seq line.
 *
 * If no more seqs are found in the file, returns <eslEOF>.
 * On parse failure, returns <eslEFORMAT>, leaves as mesg in sqfp->errbuf.
 *
 * May also throw <eslEMEM> on allocation errors.
 */
static int
header_uniprot(ESL_SQFILE *sqfp, ESL_SQ *sq)
{
  char *id          = NULL;   // entry name, from ID line
  const char *db    = NULL;   // "sp" | "tr"
  char *acc         = NULL;   // primary accession
  char *recname     = NULL;   // first top-level DE RecName: Full=
  char *subname     = NULL;   // first top-level DE SubName: Full=
  char *detext      = NULL;   // all DE lines, joined: fallback for old unstructured DE
  char *os          = NULL;   // OS lines, joined
  char *ox          = NULL;   // taxonomy id
  char *gn          = NULL;   // GN lines of the first gene, joined
  char *pe          = NULL;   // protein existence level
  char *sv          = NULL;   // sequence version
  char *desc        = NULL;   // the description we construct
  char *pname       = NULL;   // ptr to protein name: recname | subname | detext
  char *s           = NULL;
  char *tok         = NULL;
  const char *fragment = NULL; // "(Fragment)" | "(Fragments)" | NULL
  int   in_gene1    = TRUE;   // TRUE until a "GN   and" line ends the first gene
  int   n;
  int   status;

  if (sqfp->nc == 0) return eslEOF;
  while (esl_str_IsBlank(sqfp->buf)) {
    if ((status = loadbuf(sqfp)) == eslEOF) return eslEOF; /* normal */
    else if (status != eslOK) return status; /* abnormal */
  }

  if (strncmp(sqfp->buf, "ID   ", 5) != 0) ESL_SQFILE_XFAIL(eslEFORMAT, sqfp, "failed to find ID line");
  s = sqfp->buf+5;
  if (esl_strtok(&s, " ;", &tok) != eslOK)   ESL_SQFILE_XFAIL(eslEFORMAT, sqfp, "failed to parse name on ID line");
  if ((status = esl_strdup(tok, -1, &id)) != eslOK) goto ERROR;
  if (esl_strtok(&s, " ;", &tok) != eslOK)   ESL_SQFILE_XFAIL(eslEFORMAT, sqfp, "failed to parse data class on ID line");
  if      (strcmp(tok, "Reviewed")   == 0 || strcmp(tok, "STANDARD")    == 0) db = "sp";
  else if (strcmp(tok, "Unreviewed") == 0 || strcmp(tok, "PRELIMINARY") == 0) db = "tr";
  else ESL_SQFILE_XFAIL(eslEFORMAT, sqfp, "ID line data class isn't Reviewed or Unreviewed; not UniProt format?");
  sq->roff = sqfp->boff;   /* record the offset of the ID line */

  /* Look for SQ line, collecting fields as we go. */
  do {
    if ( loadbuf(sqfp) != eslOK) ESL_SQFILE_XFAIL(eslEFORMAT, sqfp, "failed to find SQ line");
    esl_strchop(sqfp->buf, sqfp->nc);
    s = sqfp->buf+5;     // <buf> is always allocated >5 bytes, but <s> is only meaningful once a strncmp() below says it's a "XX   " line

    if (strncmp(sqfp->buf, "AC   ", 5) == 0 && acc == NULL)
      {
        if (esl_strtok(&s, " ;", &tok) != eslOK) ESL_SQFILE_XFAIL(eslEFORMAT, sqfp, "failed to parse accession on AC line");
        if ((status = esl_strdup(tok, -1, &acc)) != eslOK) goto ERROR;
      }
    else if (strncmp(sqfp->buf, "DE   ", 5) == 0)
      {
        if      (strncmp(s, "RecName: Full=", 14) == 0 && recname == NULL) { if ((status = esl_strdup(s+14, -1, &recname)) != eslOK) goto ERROR; }
        else if (strncmp(s, "SubName: Full=", 14) == 0 && subname == NULL) { if ((status = esl_strdup(s+14, -1, &subname)) != eslOK) goto ERROR; }
        else if (strncmp(s, "Flags:", 6) == 0 && strstr(s, "Fragment") != NULL) fragment = (strstr(s, "Fragments") ? "(Fragments)" : "(Fragment)");
        if ((status = uniprot_cat(&detext, "", s)) != eslOK) goto ERROR;
      }
    else if (strncmp(sqfp->buf, "OS   ", 5) == 0)
      {
        if ((status = uniprot_cat(&os, "", s)) != eslOK) goto ERROR;
      }
    else if (strncmp(sqfp->buf, "OX   ", 5) == 0 && ox == NULL)
      {
        if ((status = parse_taxid(s, "NCBI_TaxID=", &(sq->tax_id))) == eslEFORMAT) ESL_SQFILE_XFAIL(eslEFORMAT, sqfp, "NCBI taxid on OX line is too large");
        if (status == eslOK && (status = esl_sprintf(&ox, "%" PRId32, sq->tax_id)) != eslOK) goto ERROR;
      }
    else if (strncmp(sqfp->buf, "GN   ", 5) == 0 && in_gene1)
      {
        if (strcmp(s, "and") == 0) in_gene1 = FALSE;
        else if ((status = uniprot_cat(&gn, "", s)) != eslOK) goto ERROR;
      }
    else if (strncmp(sqfp->buf, "PE   ", 5) == 0 && pe == NULL && isdigit((int) *s))
      {
        if ((status = esl_memstrdup(s, 1, &pe)) != eslOK) goto ERROR;
      }
    else if (strncmp(sqfp->buf, "DT   ", 5) == 0 && sv == NULL && (s = strstr(s, "sequence version ")) != NULL)
      {
        s += 17;
        if ((n = strspn(s, "0123456789")) > 0 && (status = esl_memstrdup(s, n, &sv)) != eslOK) goto ERROR;
      }
  } while (strncmp(sqfp->buf, "SQ   ", 5) != 0);

  if (acc) { if (( status = esl_sq_FormatName(sq, "%s|%s|%s", db, acc, id)) != eslOK) goto ERROR; }
  else     { if (( status = esl_sq_SetName(sq, id))                         != eslOK) goto ERROR; }                         

  if      (recname) { pname = recname; uniprot_tidy(pname, ';'); }
  else if (subname) { pname = subname; uniprot_tidy(pname, ';'); }
  else              { pname = detext;  if (pname) uniprot_tidy(pname, '.'); }
  if (os) { uniprot_tidy(os, 0);   uniprot_species(os); }
  if (gn) { uniprot_tidy(gn, ';'); }

  if (                (status = uniprot_cat(&desc, "",    pname))             != eslOK) goto ERROR;
  if (                (status = uniprot_cat(&desc, "",    fragment))          != eslOK) goto ERROR;
  if (                (status = uniprot_cat(&desc, "OS=", os))                != eslOK) goto ERROR;
  if (                (status = uniprot_cat(&desc, "OX=", ox))                != eslOK) goto ERROR;
  if (gn &&           (status = uniprot_cat(&desc, "GN=", uniprot_gene(gn)))  != eslOK) goto ERROR;
  if (                (status = uniprot_cat(&desc, "PE=", pe))                != eslOK) goto ERROR;
  if (                (status = uniprot_cat(&desc, "SV=", sv))                != eslOK) goto ERROR;
  if (desc && (status = esl_sq_SetDesc(sq, desc)) != eslOK) goto ERROR;

  if (loadbuf(sqfp) != eslOK) ESL_XFAIL(eslEFORMAT, sqfp->errbuf, "Failed to find any sequence");
  sq->hoff = sqfp->boff - 1;
  sq->doff = sqfp->boff;
  status   = eslOK;
  /* deliberate flowthrough: cleanup is the same on success and failure */
 ERROR:
  free(id);      free(acc);
  free(recname); free(subname); free(detext);
  free(os);      free(ox);      free(gn);
  free(pe);      free(sv);      free(desc);
  return status;
}


/* idline_is_uniprot()
 *
 * Used by sqfile_guess_format() to distinguish UniProt from EMBL, on
 * the first line of an entry. <s> starts with "ID   ". Returns TRUE if
 * <s> is a modern-format (2006+) UniProt ID line, with "Reviewed" or
 * "Unreviewed" status. Old Swiss-Prot ID lines (pre-2006) are
 * autodetected as EMBL. They can still be read with the UniProt parser by
 * assertion.
 *   ID   SNRPA_DROME             Reviewed;         216 AA.          UniProt
 *   ID   SNRPA_DROME    STANDARD;      PRT;   216 AA.               EMBL (old Swiss-Prot)
 *   ID   X06347; SV 1; linear; mRNA; STD; HUM; 1209 BP.             EMBL
 *   ID   HSSNRPA    standard; RNA; HUM; 1209 BP.                    EMBL, old format
 */
static int
idline_is_uniprot(const char *s)
{
  s += 5;                       // skip "ID   "
  s += strcspn(s, " \t\r\n");   // skip entry name
  s += strspn (s, " \t");
  return (strncmp(s, "Reviewed;", 9) == 0 || strncmp(s, "Unreviewed;", 11) == 0) ? TRUE : FALSE;
}

/* uniprot_cat()
 *
 * Append <key><val> to the string <*dest>, with a space separator if
 * <*dest> is nonempty. Do nothing if <val> is NULL or empty. Used
 * both to join continuation lines (with <key> = "") and to build the
 * description ("OS=", "OX=", etc.).
 *
 * Throws <eslEMEM> on allocation failure.
 */
static int
uniprot_cat(char **dest, const char *key, const char *val)
{
  int status;

  if (val == NULL || *val == '\0') return eslOK;
  if (*dest != NULL && **dest != '\0' && (status = esl_strcat(dest, -1, " ", 1)) != eslOK) return status;
  if ((status = esl_strcat(dest, -1, key, -1)) != eslOK) return status;
  return esl_strcat(dest, -1, val, -1);
}

/* uniprot_tidy()
 *
 * Clean up a UniProt field value <s> in place: remove evidence tags
 * ("{ECO:...}") and the whitespace preceding them, then trailing
 * whitespace and one trailing <endc> (';' or '.', depending on the
 * field; or 0 for none), if present. For example,
 *   "Small heat shock protein IbpB {ECO:0000255|HAMAP-Rule:MF_02001};"
 * becomes "Small heat shock protein IbpB".
 */
static void
uniprot_tidy(char *s, char endc)
{
  char   *r = NULL;   // read ptr
  char   *w = NULL;   // write ptr
  char   *e = NULL;   // end of an evidence tag
  int64_t n;

  for (r = w = s; *r != '\0'; )
    {
      if (strncmp(r, "{ECO:", 5) == 0 && (e = strchr(r, '}')) != NULL)
        {
          while (w > s && isspace((int) w[-1])) w--;
          r = e+1;
        }
      else *w++ = *r++;
    }
  *w = '\0';

  n = strlen(s);
  while (n > 0 && isspace((int) s[n-1])) n--;
  if    (n > 0 && endc && s[n-1] == endc)  n--;
  while (n > 0 && isspace((int) s[n-1])) n--;
  s[n] = '\0';
}

/* uniprot_species()
 *
 * Given the joined OS lines, tidied by uniprot_tidy() but with their
 * terminal period still there, as in
 *   "Murine minute virus (strain MVM prototype) (MVM) (Murine minute virus (strain MVM(p)))."
 * truncate <os> in place to the scientific name that UniProt FASTA
 * uses, by removing trailing parenthesized common names and synonyms,
 * but stopping at a strain or isolate designation:
 *   "Murine minute virus (strain MVM prototype)"
 * Parenthesized groups may be nested.
 *
 * The OS line's terminal period isn't doubled when the name ends in
 * an abbreviation, as in "Streptomyces sp.", so we keep a period
 * after " sp".
 */
static void
uniprot_species(char *os)
{
  int64_t n = strlen(os);
  int64_t i;
  int     depth;

  if (n > 0 && os[n-1] == '.' && ! (n >= 4 && strncmp(os+n-4, " sp.", 4) == 0)) os[--n] = '\0';

  while (n > 0 && os[n-1] == ')')
    {
      for (depth = 0, i = n-1; i >= 0; i--)
        {
          if      (os[i] == ')') depth++;
          else if (os[i] == '(' && --depth == 0) break;
        }
      if (i <= 0 || os[i-1] != ' ') break;  // unbalanced, or "(" isn't the start of a " (...)" group: leave it alone
      if (strncmp(os+i+1, "strain", 6) == 0 || strncmp(os+i+1, "isolate", 7) == 0 || strncmp(os+i+1, "Isolate", 7) == 0) break;  // "strain" also matches "strains"
      n = i-1;
      os[n] = '\0';
    }
}

/* uniprot_gene()
 *
 * Given the joined GN lines for an entry's first gene, tidied by
 * uniprot_tidy(), as in
 *   "Name=rmf; OrderedLocusNames=b0953, JW0936"
 * return a pointer into <gn> to the gene name that UniProt FASTA
 * uses: the Name if there is one; else the first OrderedLocusName;
 * else the first ORFName. Return NULL if there's none of these (as
 * in old-format unstructured GN lines). <gn> is modified.
 *
 * Gene names can contain ';' and ',' (as in "Name=PHT4;4;" and
 * "Name=ARG5,6;"), so fields are only delimited by "; " and list
 * items by ", ".
 */
static char *
uniprot_gene(char *gn)
{
  const char *key[3] = { "Name=", "OrderedLocusNames=", "ORFNames=" };
  char       *val[3] = { NULL, NULL, NULL };
  char       *field = NULL;
  char       *s     = NULL;
  int         k;

  while (*gn != '\0')
    {
      while (isspace((int) *gn)) gn++;
      field = gn;
      for ( ; *gn != '\0'; gn++)
        if (*gn == ';' && (gn[1] == '\0' || isspace((int) gn[1]))) { *gn++ = '\0'; break; }

      for (k = 0; k < 3; k++)
        if (val[k] == NULL && strncmp(field, key[k], strlen(key[k])) == 0)
          {
            val[k] = field + strlen(key[k]);
            if ((s = strstr(val[k], ", ")) != NULL) *s = '\0';
            esl_strchop(val[k], -1);
          }
    }
  return (val[0] ? val[0] : (val[1] ? val[1] : val[2]));
}
/*------------- end, internal functions (UniProt)----------------*/



/*****************************************************************
 * 14. Internal functions (GenBank) 
 *****************************************************************/ 
/* NCBI GenBank sequence database format.
 * See GenBank release notes; for example,
 * ftp://ftp.ncbi.nih.gov/genbank/gbrel.txt
 */

static void
config_genbank(ESL_SQFILE *sqfp)
{
  sqfp->is_linebased      = TRUE;
  sqfp->eof_is_ok         = FALSE;/* records end with //  */
  sqfp->parse_header      = &header_genbank;
  sqfp->parse_end         = &end_genbank;
  sqfp->recstart          = "LOCUS   ";
}

static void
inmap_genbank(ESL_SQFILE *sqfp, const ESL_DSQ *abc_inmap)
{
  int x;

  if (abc_inmap != NULL) {
    for (x = 0; x < 128; x++) sqfp->inmap[x] = abc_inmap[x];
    sqfp->inmap['-']  = eslDSQ_ILLEGAL;                      // don't let the abc_inmap map the gap char; this is an ungapped file format
  } else {
    for (x =  0;  x < 128;  x++) sqfp->inmap[x] = eslDSQ_ILLEGAL;
    for (x = 'A'; x <= 'Z'; x++) sqfp->inmap[x] = x;
    for (x = 'a'; x <= 'z'; x++) sqfp->inmap[x] = x;
  }
  for (x = '0'; x <= '9'; x++)
    sqfp->inmap[x] = eslDSQ_IGNORED;
  sqfp->inmap['*']  = (abc_inmap ? abc_inmap['*'] : '*');  // accept * as a nonresidue/stop codon character
  sqfp->inmap[' ']  = eslDSQ_IGNORED;
  sqfp->inmap['\t'] = eslDSQ_IGNORED;
  sqfp->inmap['\n'] = eslDSQ_IGNORED;
  sqfp->inmap['\r'] = eslDSQ_IGNORED;/* DOS eol compatibility */
  sqfp->inmap['/']  = eslDSQ_EOD;
}

/* header_genbank()
 * 
 * sqfp->buf is the first (LOCUS) line of the entry, or a line before
 * it (in which case we'll scan forwards to find the LOCUS line - even
 * skipping non-blank lines, because there are sometimes headers at
 * the start of GenBank files).
 * 
 * On success, returns <eslOK> and:
 *   sq->name  contains sequence name (and may have been reallocated, changing sq->nalloc)
 *   sq->acc   contains seq accession (and may have been reallocated, changing sq->aalloc)
 *   sq->desc  contains description line (and may have been reallocated, changing sq->dalloc)
 *   sq->tax_id is the NCBI taxonomy id, or -1 if none was found
 *   sq->roff  has been set to the record offset
 *   sq->doff  has been set to the data offset (start of sequence line)
 *   sqfp->buf is the first seq line.
 * 
 * If no more seqs are found in the file, returns <eslEOF>.
 * On parse failure, returns <eslEFORMAT>, leaves as mesg in sqfp->errbuf.
 * 
 * May also throw <eslEMEM> on allocation errors.
 */
static int
header_genbank(ESL_SQFILE *sqfp, ESL_SQ *sq)
{
  char *s;
  char *tok;
  int   status;

  /* Find LOCUS line, ignoring a file header.  */
  if (sqfp->nc == 0) return eslEOF;
  while (strncmp(sqfp->buf, "LOCUS   ", 8) != 0) {
    if ((status = loadbuf(sqfp)) == eslEOF) return eslEOF; /* normal   */
    else if (status != eslOK) return status;                /* abnormal */
  } 
  
  s = sqfp->buf+12;
  if ( esl_strtok(&s, " ", &tok) != eslOK)
    ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "failed to parse name on LOCUS line");
  if ((status = esl_sq_SetName(sq, tok)) != eslOK) return status;
  sq->roff = sqfp->boff;/* record the disk offset to the LOCUS line */
  
  /* Look for ORIGIN line, parsing optional info as we go. */
  do {
    if ( loadbuf(sqfp) != eslOK) ESL_FAIL(eslEFORMAT, sqfp->errbuf, "Failed to find ORIGIN line");

    /* Optional VERSION line is parsed as "accession". */
    if (strncmp(sqfp->buf, "VERSION   ", 10) == 0)
    {
      s = sqfp->buf+12;
      if ( esl_strtok(&s, " \t\r\n", &tok) != eslOK)   // \r: don't take the \r of a \r\n line ending into the accession
        ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "failed to parse VERSION line");
      if ((status = esl_sq_SetAccession(sq, tok)) != eslOK) return status;
    }

    /* Optional DEFINITION Line is parsed as "description". */
    if (strncmp(sqfp->buf, "DEFINITION ", 11) == 0)
    {
      s = sqfp->buf+12;
      esl_strchop(s, sqfp->nc-12);
      if ((status = esl_sq_AppendDesc(sq, s)) != eslOK)
        ESL_SQFILE_FAIL(status, sqfp, "failed to parse desc on DEFINITION line");
    }

    /* Optional NCBI taxonomy id, from a db_xref in the FEATURES table's source feature:
     *   FEATURES             Location/Qualifiers
     *        source          1..18023
     *                        /db_xref="taxon:1913581"
     * Feature lines are indented. We take the first one we see.
     */
    if (sqfp->buf[0] == ' ' && sq->tax_id == -1 &&
        parse_taxid(sqfp->buf, "/db_xref=\"taxon:", &(sq->tax_id)) == eslEFORMAT)
      ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "NCBI taxid in db_xref is too large");
  } while (strncmp(sqfp->buf, "ORIGIN", 6) != 0);

  if (loadbuf(sqfp) != eslOK) ESL_FAIL(eslEFORMAT, sqfp->errbuf, "Failed to find any sequence");
  sq->hoff = sqfp->boff - 1;
  sq->doff = sqfp->boff;
  return eslOK;
}
  
static int
end_genbank(ESL_SQFILE *sqfp, ESL_SQ *sq)
{
  int status;

  if (strncmp(sqfp->buf, "//", 2) != 0) ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "did not find // terminator at end of seq record");
  sq->eoff = sqfp->boff + sqfp->nc - 1;
  status = loadbuf(sqfp);
  if      (status == eslEOF) return eslOK; /* ok, actually; we'll detect EOF on next sq read */
  else if (status == eslOK)  return eslOK;
  else                       return status;
}
/*------------- end, internal functions (GenBank) ----------------*/




/*****************************************************************
 * 15. Internal functions (daemon)
 *****************************************************************/

/* Special case FASTA format where each sequence is terminated with "//".
 * 
 * The use case is where the sequences are being read from a pipe and a
 * way is needed to signal the end of the sequence so it can be processed.
 * The next sequence might not be in the pipe, so the usual '>' is not
 * present to signal the end of the sequence.  Also, an EOF is not
 * an option, since the daemon might run continuously.
 */

static void
config_daemon(ESL_SQFILE *sqfp)
{
  sqfp->is_linebased = FALSE;
  sqfp->eof_is_ok    = FALSE;
  sqfp->parse_header = &header_fasta;
  sqfp->parse_end    = &end_daemon;
  sqfp->recstart     = NULL;   // daemon format is for streamed queries; it can't be read in chunks
}

static void
inmap_daemon(ESL_SQFILE *sqfp, const ESL_DSQ *abc_inmap)
{
  int x;

  if (abc_inmap != NULL) {
    for (x = 0; x < 128; x++) sqfp->inmap[x] = abc_inmap[x];
    sqfp->inmap['-']  = eslDSQ_ILLEGAL;                      // don't let the abc_inmap map the gap char; this is an ungapped file format
  } else {
    for (x =  0;  x < 128;  x++) sqfp->inmap[x] = eslDSQ_ILLEGAL;
    for (x = 'A'; x <= 'Z'; x++) sqfp->inmap[x] = x;
    for (x = 'a'; x <= 'z'; x++) sqfp->inmap[x] = x;
  }
  sqfp->inmap['*']  = (abc_inmap ? abc_inmap['*'] : '*');  // accept * as a nonresidue/stop codon character
  sqfp->inmap[' ']  = eslDSQ_IGNORED;
  sqfp->inmap['\t'] = eslDSQ_IGNORED;
  sqfp->inmap['\r'] = eslDSQ_IGNORED;/* DOS eol compatibility */
  sqfp->inmap['\n'] = eslDSQ_EOL;
  sqfp->inmap['/']  = eslDSQ_EOD;
  /* \n is special - fasta reader detects it as an eol */
}


/* end_daemon()
 * 
 * Special case FASTA format where each sequence is terminated with "//".
 * 
 * The use case is were the sequences are being read from a pipe and a
 * way is needed to signal the end of the sequence so it can be processed.
 */
static int 
end_daemon(ESL_SQFILE *sqfp, ESL_SQ *sq)
{
  ESL_UNUSED(sq);
  char  c;

  if (sqfp->nc < 3) ESL_FAIL(eslEFORMAT, sqfp->errbuf, "Whoops, daemon input stream is corrupted");

  c =  sqfp->buf[sqfp->bpos++];
  if (c != '/') ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "did not find // terminator at end of seq record");

  c =  sqfp->buf[sqfp->bpos++];
  if (c != '/') ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "did not find // terminator at end of seq record");

  /* skip to the end of the // line (\n or \r\n), and past its \n.
   * header_fasta() skips any blank lines after it, as whitespace
   * before the next record.
   */
  while (c != '\n' && sqfp->bpos < sqfp->nc) c =  sqfp->buf[sqfp->bpos++];
  if (c == '\n' && sqfp->linenumber != -1) sqfp->linenumber++;

  return eslOK;
}
/*---------------- end, internal functions (daemon) -------------*/


/*****************************************************************
 * 16. Internal functions (hmmpgmd)
 *****************************************************************/

static int
fileheader_hmmpgmd(ESL_SQFILE *sqfp)
{
  char c;
  int  status = eslOK;

  /* We've just loaded first buffer, after an Open. First char should be the # of the hmmpgmd file,
   * but let's tolerate leading whitespace anyway
   */
  c =  sqfp->buf[sqfp->bpos];
  while (status == eslOK && isspace(c)) status = nextchar(sqfp, &c); /* skip space (including \n, \r) */
  if (status == eslEOF) return eslEOF;

  if (c != '#') ESL_FAIL(eslEFORMAT, sqfp->errbuf, "hmmpgmd file expected to start with #");

  /* skip first line (ending in \n or \r\n); remainder of file is FASTA format */
  while (status == eslOK && c != '\n') status = nextchar(sqfp, &c); 
  if (status == eslEOF) ESL_SQFILE_FAIL(eslEFORMAT, sqfp, "hmmpgmd # header line doesn't end in \\n");

  /* next character read should be the '>' of the first FASTA record. We're properly positioned at "start of file". */
  return eslOK;
}
/*------------- end, internal functions (hmmpgmd) ---------------*/




/*****************************************************************
 * 17. Benchmark driver
 *****************************************************************/ 
#ifdef eslSQFILE_BENCHMARK
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

#include "easel.h"
#include "esl_getopts.h"
#include "esl_sq.h"
#include "esl_sqfile.h"
#include "esl_stopwatch.h"

static ESL_OPTIONS options[] = {
  /* name           type      default  env  range toggles reqs incomp        help                                       docgroup*/
  { "-h",        eslARG_NONE,   FALSE,  NULL, NULL,  NULL,  NULL,     NULL, "show brief help on version and usage",               0 },
  { "-w",        eslARG_NONE,   FALSE,  NULL, NULL,  NULL,  NULL,     NULL, "do warm times. default is cold",                     0 },
  { "-B",        eslARG_INT,  "65536",  NULL, NULL,  NULL,  NULL,     NULL, "buffer size for fread() test",                       0 },
  { "-C",        eslARG_INT,    "100",  NULL, NULL,  NULL,  NULL,     NULL, "context size for ReadWindow()",                      0 },
  { "-W",        eslARG_INT, "262144",  NULL, NULL,  NULL,  NULL,     NULL, "window size for ReadWindow()",                       0 },
  { "-N",        eslARG_INT,"1048576",  NULL,"n>0",  NULL,  NULL,     NULL, "chunk size (bytes) for ReadChunk()",                 0 },
  { "-2",        eslARG_NONE,   FALSE,  NULL, NULL,  NULL,  NULL,"--amino", "with ReadWindow(), do both strands",                 0 },
  { "--format",  eslARG_STRING,  NULL,  NULL, NULL,  NULL,  NULL,     NULL, "assert <seqfile> is in format <s>",                  0 },
  { "--amino",   eslARG_NONE,   FALSE,  NULL, NULL,  NULL,  NULL,  "--dna", "use digital mode + protein alphabet, not text mode", 0 },
  { "--dna",     eslARG_NONE,   FALSE,  NULL, NULL,  NULL,  NULL,"--amino", "use digital mode + DNA alphabet, not text mode",     0 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options] <seqfile>";
static char banner[] = "benchmark driver for sqfile module";

#define BENCHMARK_BLOCKSIZE 1000   // same as HMMER's BLOCK_SIZE for ReadBlock() in phmmer, hmmsearch

static void
benchmark_fread(const char *filename, int bufsize, int64_t *ret_filesize)
{
  FILE   *fp       = NULL;
  char   *buf      = NULL;
  int64_t filesize = 0;
  int     n;

  if ((fp  = fopen(filename, "rb"))          == NULL) esl_fatal("failed to open file %s", filename);
  if ((buf = malloc(sizeof(char) * bufsize)) == NULL) esl_fatal("malloc failed");
  
  while ((n = fread(buf, sizeof(char), bufsize, fp)) > 0) 
    filesize += n;

  if (  ferror(fp)) esl_fatal("fread failed");
  if (! feof(fp))   esl_fatal("fread not at EOF");

  free(buf);
  fclose(fp);
  *ret_filesize = filesize;
}

int
main(int argc, char **argv)
{
  ESL_GETOPTS   *go       = esl_getopts_CreateDefaultApp(options, 1, argc, argv, banner, usage);
  ESL_STOPWATCH *w        = esl_stopwatch_Create();
  ESL_ALPHABET  *abc      = NULL;
  ESL_SQ        *sq       = NULL;
  ESL_SQ_BLOCK  *blk      = NULL;
  ESL_SQFILE    *sqfp     = NULL;
  ESL_SQFILE    *chunkfp  = NULL;
  ESL_SQFILE_CHUNK *chu   = NULL;
  char          *filename = esl_opt_GetArg(go, 1);
  int            format   = eslSQFILE_UNKNOWN;
  int            bufsize  = esl_opt_GetInteger(go, "-B");
  int            C        = esl_opt_GetInteger(go, "-C");
  int            W        = esl_opt_GetInteger(go, "-W");
  int            do_crick = esl_opt_GetBoolean(go, "-2");
  int            do_warm  = esl_opt_GetBoolean(go, "-w");
  int64_t        nbytes   = esl_opt_GetInteger(go, "-N");
  int64_t        nseq;
  int64_t        nres;
  int64_t        filesize;
  int            which;
  int            i;
  int            status;

  /* For the ReadChunk() benchmarks, the <nseq> column is the number
   * of chunks, except for "ReadChunk()+Read():", where it's the
   * number of sequences parsed from them. <nres> is the number of
   * bytes read for "ReadChunk():", and the number of residues for
   * "ReadChunk()+Read():". The ReadChunk() benchmarks run
   * single-threaded; they measure the serial cost of reading chunks
   * (done by one thread at a time), and the total overhead of chunking.
   */
  static const char *benchmark[] = {
    "fread():",
    "Read():",
    "ReadWindow():",
    "ReadInfo():",
    "ReadBlock():",
    "ReadChunk():",
    "ReadChunk()+Read():",
  };
  int nbenchmark = sizeof(benchmark) / sizeof(benchmark[0]);

  if (esl_opt_IsOn(go, "--format")) {
    format = esl_sqfile_EncodeFormat(esl_opt_GetString(go, "--format"));
    if (format == eslSQFILE_UNKNOWN) esl_fatal("unrecognized database format %s\n", esl_opt_GetString(go, "--format"));
  }

  if      (esl_opt_GetBoolean(go, "--amino")) abc = esl_alphabet_Create(eslAMINO);
  else if (esl_opt_GetBoolean(go, "--dna"))   abc = esl_alphabet_Create(eslDNA);

  printf("%-20s %7s %7s %7s %7s %15s %15s\n",
         "which", "real", "user", "sys", "GB/sec", "nseq", "nres");
  fflush(stdout);

  for (which = 0; which < nbenchmark; which++)
    {
      if (do_warm)
        benchmark_fread(filename, bufsize, &filesize);
      else
        {
          status = esl_file_FlushCache(filename);
          if      (status == eslENOTFOUND)       esl_fatal("failed to open file %s", filename);
          else if (status == eslEUNIMPLEMENTED)  esl_fatal("can't flush cache on this system; use -w");
          else if (status != eslOK)              esl_fatal("failed to flush cache for %s", filename);
        }

      /* A little fragile but it's just an internal benchmarking program:
       * the <which> index must match the order in the <benchmarks[]> array.
       */
      if (which > 0) {
        if (abc) {
          if (esl_sqfile_OpenDigital(abc, filename, format, NULL, &sqfp) != eslOK) esl_fatal("failed to open %s", filename);
          sq = esl_sq_CreateDigital(abc);
        } else {
          if (esl_sqfile_Open(filename, format, NULL, &sqfp) != eslOK) esl_fatal("failed to open %s", filename);          
          sq = esl_sq_Create();
        }

        if (which == 4) {
          blk = (abc ? esl_sq_CreateDigitalBlock(BENCHMARK_BLOCKSIZE, abc) : esl_sq_CreateBlock(BENCHMARK_BLOCKSIZE));
          if (! blk) esl_fatal("failed to create sequence block");
        }

        if (which >= 5) {
          if (! esl_sqfile_IsChunkable(sqfp)) {
            printf("%-20s %7s (%s format can't be read in chunks)\n", benchmark[which], "-", esl_sqfile_DecodeFormat(sqfp->format));
            esl_sqfile_Close(sqfp);
            esl_sq_Destroy(sq);
            continue;
          }
          if ((chu = esl_sqfile_CreateChunk()) == NULL)                     esl_fatal("failed to create chunk");
          if (which == 6 && esl_sqfile_CreateChunkParser(sqfp, &chunkfp) != eslOK) esl_fatal("failed to create chunk parser");
        }
      }

      nres = nseq = 0;
      esl_stopwatch_Start(w);
      if (which == 0)
        {
          benchmark_fread(filename, bufsize, &filesize);
        }
      else if (which == 1)
        {
          while ((status = esl_sqfile_Read(sqfp, sq)) == eslOK)
            { nseq++; nres += sq->L; esl_sq_Reuse(sq); }
          if (status != eslEOF) esl_fatal("Read() failed: %s", esl_sqfile_GetErrorBuf(sqfp));
        }
      else if (which == 2)
        {
          while ((status = esl_sqfile_ReadWindow(sqfp, C, W, sq)) != eslEOF)
            { 
              if        (status == eslEOD) {
                if (!do_crick || W < 0) { nseq++; esl_sq_Reuse(sq); }
                if (do_crick)           { W = -W; }
                continue;
              } else if (status != eslOK) esl_fatal("ReadWindow() failed: %s", esl_sqfile_GetErrorBuf(sqfp));
              nres += sq->W;
            }
          /* Note: the -W trick for ReadWindow's reverse complement is
           * inefficient. This is already noted in its
           * documentation. nhmmer does not use it. It reverse
           * complements each window as it reads in the forward
           * direction only.
           */
        }
      else if (which == 3)
        {
          while ((status = esl_sqfile_ReadInfo(sqfp, sq)) == eslOK)
            { nseq++; nres += sq->L; esl_sq_Reuse(sq); }
          if (status != eslEOF) esl_fatal("ReadInfo() failed: %s", esl_sqfile_GetErrorBuf(sqfp));
        }
      else if (which == 4)
        {
          while ((status = esl_sqfile_ReadBlock(sqfp, blk, -1, -1, FALSE, FALSE)) == eslOK)
            {
              for (i = 0; i < blk->count; i++)
                { nseq++; nres += blk->list[i].L; esl_sq_Reuse(blk->list + i); }
            }
          if (status != eslEOF) esl_fatal("ReadBlock() failed: %s", esl_sqfile_GetErrorBuf(sqfp));
        }
      else if (which == 5)
        {
          while ((status = esl_sqfile_ReadChunk(sqfp, nbytes, chu)) == eslOK)
            { nseq++; nres += chu->n; }
          if (status != eslEOF) esl_fatal("ReadChunk() failed");
        }
      else if (which == 6)
        {
          while ((status = esl_sqfile_ReadChunk(sqfp, nbytes, chu)) == eslOK)
            {
              if (esl_sqfile_SetChunk(chunkfp, chu) != eslOK) esl_fatal("SetChunk() failed");
              while ((status = esl_sqfile_Read(chunkfp, sq)) == eslOK)
                { nseq++; nres += sq->L; esl_sq_Reuse(sq); }
              if (status != eslEOF) esl_fatal("Read() of chunk failed: %s", esl_sqfile_GetErrorBuf(chunkfp));
            }
          if (status != eslEOF) esl_fatal("ReadChunk() failed");
        }

      esl_stopwatch_Stop(w); 

      printf("%-20s %7.2f %7.2f %7.2f %7.2f %15" PRId64 " %15" PRId64 "\n",
             benchmark[which], w->elapsed, w->user, w->sys, 
             filesize / w->elapsed / 1.0e9,
             nseq, nres);
      fflush(stdout);

      if (which > 0) {
        esl_sqfile_Close(sqfp);
        esl_sq_Destroy(sq);
        esl_sq_DestroyBlock(blk);        blk     = NULL;
        esl_sqfile_Close(chunkfp);       chunkfp = NULL;   // Close(), DestroyChunk() are no-ops on NULL
        esl_sqfile_DestroyChunk(chu);    chu     = NULL;
      }
    }

  esl_stopwatch_Destroy(w);
  esl_alphabet_Destroy(abc);
  esl_getopts_Destroy(go);
  return 0;
}
#endif /*eslSQFILE_BENCHMARK*/
/*-------------- end, benchmark driver --------------------------*/



/*****************************************************************
 * 18. Unit tests
 *****************************************************************/ 
#ifdef eslSQFILE_TESTDRIVE

#include "esl_keyhash.h"
#include "esl_random.h"
#include "esl_randomseq.h"
#include "esl_vectorops.h"

static void
synthesize_testseqs(ESL_RANDOMNESS *r, ESL_ALPHABET *abc, int maxL, int N, ESL_SQ ***ret_sqarr)
{
  ESL_SQ **sqarr  = NULL;
  ESL_KEYHASH *kh = esl_keyhash_Create();
  float   *fq     = NULL;
  char    *buf    = NULL;
  int      maxn   = eslSQ_NAMECHUNK*2;
  int      maxa   = eslSQ_ACCCHUNK*2;
  int      maxd   = eslSQ_DESCCHUNK*2;
  int      n      = ESL_MAX( maxn, ESL_MAX(maxa, maxd));
  char     ascii[128];
  float    af[128];
  int      i, pos;
  int      x;

  if ((sqarr = malloc(sizeof(ESL_SQ *) * N))       == NULL) esl_fatal("malloc failed");
  if ((fq    = malloc(sizeof(float)    * abc->Kp)) == NULL) esl_fatal("malloc failed");
  if ((buf   = malloc(sizeof(char)     * (n+1)))   == NULL) esl_fatal("malloc failed");

  /* Set a residue frequency vector that's going to sample degenerate residues too */
  esl_vec_FSet(fq, abc->Kp, 0.0);
  esl_vec_FSet(fq, abc->K,  0.9 / (float) abc->K);
  esl_vec_FSet(fq + abc->K + 1, abc->Kp - abc->K - 2, 0.1 / (float) (abc->Kp - abc->K - 2));

  /* Set an ASCII frequency vector that'll sample all nonspace chars */
  for (x = 0; x < 128; x++) {
    ascii[x] = (char) x;
    if      (isalpha(x))             af[x] = 3.0;
    else if (isdigit(x))             af[x] = 2.0;
    else if (ispunct(x) && x != '%') af[x] = 1.0; /* disallow %; it'll screw up printf()-like Set calls */
    else                             af[x] = 0.0;
  }
  esl_vec_FNorm(af, 128);

  for (i = 0; i < N; i++)
    {
      if ((sqarr[i] = esl_sq_CreateDigital(abc)) == NULL) esl_fatal("failed to allocate seq %d", i);

      do {
	n = esl_rnd_Roll(r, maxn) + 1; /* 1..maxn */
	esl_rsq_fIID(r, ascii, af, 128, n, buf);
	buf[n] = '\0';
      }	while (ispunct(buf[0]) ||                                // #, // are bad things for names to start with, in Stockholm format 
               esl_keyhash_Store(kh, buf, n, NULL) == eslEDUP);  // Make sure names are unique.
      esl_sq_SetName(sqarr[i], buf);

      if (esl_rnd_Roll(r, 2) == 0) { /* 50% chance of an accession */
	n = esl_rnd_Roll(r, maxa) + 1; 
	esl_rsq_fIID(r, ascii, af, 128, n, buf);
	buf[n] = '\0';
	esl_sq_SetAccession(sqarr[i], buf);
      }

      if (esl_rnd_Roll(r, 2) == 0) { /* 50% chance of a description */
	n = esl_rnd_Roll(r, maxd) + 1;
	esl_rsq_fIID(r, ascii, af, 128, n, buf);
	buf[n] = '\0';
	for (pos = 1; pos < n-1; pos++) {                 /* avoid first, last char, and... */
	  if (esl_rnd_Roll(r, 10)  == 0) buf[pos] = ' ';  /* ...sprinkle with spaces... */
	  if (esl_rnd_Roll(r, 100) == 0) buf[pos] = '\t'; /* ...and tabs. */
	}
	esl_sq_SetDesc(sqarr[i], buf);
      }

      n = esl_rnd_Roll(r, (maxL+1)); /* choose seqlen =  0..maxL; 0 length seqs occur in real dbs */
      esl_sq_GrowTo(sqarr[i], n);
      esl_rsq_xfIID(r, fq, abc->Kp, n, sqarr[i]->dsq);

      esl_sq_SetCoordComplete(sqarr[i], n);
    }

  *ret_sqarr = sqarr;
  free(buf);
  free(fq);
  esl_keyhash_Destroy(kh);
  return;
}

/* Write an uglified FASTA file to a stream.
 * Also, remember where the start of the descline and first
 * seq line are, in sq->{roff,doff}. We'll compare against
 * what the input function thinks these locations are.
 */
static void
write_ugly_fasta(ESL_RANDOMNESS *r, FILE *fp, ESL_SQ *sq)
{
  char buf[61];
  int  pos;
  
  sq->roff = ftello(fp);
  fputc('>', fp);
  while (esl_rnd_Roll(r, 10) == 0) fputc(' ', fp);
  fprintf(fp, "%s", sq->name);
  while (esl_rnd_Roll(r, 10) == 0) fputc(' ', fp);
  if (sq->desc[0] != 0) fprintf(fp, " %s", sq->desc);
  fputc('\n', fp);

  sq->doff = ftello(fp);             
  buf[60] = '\0';
  for (pos = 1; pos <= sq->n; pos+=60)
    {
      while (esl_rnd_Roll(r, 10) == 0) fputc(' ', fp);
      esl_dsq_TextizeN(sq->abc, sq->dsq+pos, 60, buf);
      fputs(buf, fp);
      fputc('\n', fp);
    }
  while (esl_rnd_Roll(r, 10) == 0) fputc('\n', fp);

  sq->eoff = ftello(fp) - 1;
  if (sq->n == 0) sq->doff = sq->eoff+1;  // Deals with an edge case, an L=0 seq with multiple newlines.
}

static void
write_spaced_fasta(FILE *fp, ESL_SQ *sq)
{
  char buf[64];
  int  pos;

  sq->roff = ftello(fp);
  fprintf(fp, ">%s", sq->name);
  if (sq->desc[0] != 0) fprintf(fp, " %s", sq->desc);
  fputc('\n', fp);

  sq->doff = ftello(fp);
  buf[10]  = '\0';
  for (pos = 1; pos <= sq->n; pos += 10)
    {
      esl_dsq_TextizeN(sq->abc, sq->dsq+pos, 10, buf);
      fputs(buf, fp);
      if (pos+9 >= sq->n || (pos+9) % 60 == 0) fputc('\n',  fp);
      else                                     fputc(' ', fp);
    }
  sq->eoff = ftello(fp) - 1;
}

/* write_mixed_fasta()
 *
 * Write a FASTA file with deliberately inconsistent line lengths: each
 * record is either 60 residues per line, or all on one line. This tests our
 * detection of "well-formatted" files for bpl/rpl subseq indexing.
 */
static void
write_mixed_fasta(ESL_RANDOMNESS *r, FILE *fp, ESL_SQ *sq)
{
  char *buf = NULL;
  int   w;
  int   pos;

  if ((buf = malloc(sizeof(char) * (sq->n+1))) == NULL) esl_fatal("malloc failed");
  esl_dsq_TextizeN(sq->abc, sq->dsq+1, sq->n, buf);
  buf[sq->n] = '\0';

  w = (esl_rnd_Roll(r, 2) == 0) ? 60 : ESL_MAX(1, sq->n);  // 60 residues per line, or all on one line 

  sq->roff = ftello(fp);
  fprintf(fp, ">%s", sq->name);
  if (sq->desc[0] != 0) fprintf(fp, " %s", sq->desc);
  sq->hoff = ftello(fp);    // unlike the writers above, we have to set hoff: sqarr[] offsets are stale from mode 2 by now 
  fputc('\n', fp);

  sq->doff = ftello(fp);
  for (pos = 0; pos < sq->n; pos += w)
    fprintf(fp, "%.*s\n", (int) ESL_MIN(w, sq->n-pos), buf+pos);
  sq->eoff = ftello(fp) - 1;
  free(buf);
}

static void
check_geometry(int mode, int bpl, int rpl, char *msg)
{
  switch (mode) {
  case 0:  if (bpl != 0)               esl_fatal(msg); break; // uglified: bpl should be invalid (rpl might not be) 
  case 1:  if (rpl != 60 || bpl == 0)  esl_fatal(msg); break; // spaced: bpl, rpl should be valid 
  case 2:  if (rpl != 60 || bpl != 61) esl_fatal(msg); break; // normal: bpl, rpl should be valid, w/ bpl=rpl+1 
  case 3:  break;   // mixed: bpl,rpl could come out either way here; utest_subseq_geometry() pins down the exact cases
  }
}

static void
make_ssi_index(ESL_ALPHABET *abc, const char *tmpfile, int format, char *ssifile, int mode)
{ 
  char       *msg  = "sqfile unit testing: failed to make SSI index";
  ESL_NEWSSI *ns   = NULL;
  ESL_SQFILE *sqfp = NULL;
  ESL_SQ     *sq   = esl_sq_CreateDigital(abc);
  uint16_t    fh   = 0;
  int         status;

  int         bpl, rpl;
 
  snprintf(ssifile, 32, "%s.ssi", tmpfile);  // 32 is the allocation size of ssifile, from main()
  if (esl_newssi_Open(ssifile, TRUE, &ns)                       != eslOK) esl_fatal(msg);
  if (esl_newssi_AddFile(ns, tmpfile, format, &fh)              != eslOK) esl_fatal(msg);
  if (esl_sqfile_OpenDigital(abc, tmpfile, format, NULL, &sqfp) != eslOK) esl_fatal(msg);
  while ((status = esl_sqfile_ReadInfo(sqfp, sq)) == eslOK)
    {
      if (esl_newssi_AddKey(ns, sq->name, fh, sq->roff, sq->doff, sq->L)   != eslOK) esl_fatal(msg);
      if (sq->acc[0] != '\0' && esl_newssi_AddAlias(ns, sq->acc, sq->name) != eslOK) esl_fatal(msg);
      esl_sq_Reuse(sq);
    }
  if (status != eslEOF) esl_fatal(msg);
  
  bpl = sqfp->bpl;
  rpl = sqfp->rpl;
  if (bpl > 0 && rpl > 0) 
    if ((status = esl_newssi_SetSubseq(ns, fh, bpl, rpl)) != eslOK) esl_fatal(msg);
  
  if (esl_newssi_Write(ns) != eslOK)  esl_fatal(msg);

  check_geometry(mode, sqfp->bpl, sqfp->rpl, msg);

  esl_sqfile_Close(sqfp);
  esl_newssi_Close(ns);
  esl_sq_Destroy(sq);
}

static void
utest_read(ESL_ALPHABET *abc, ESL_SQ **sqarr, int N, char *seqfile, int format, int mode)
{
  char       *msg         = "sqfile complete read unit test failed";
  ESL_SQ     *sq          = esl_sq_CreateDigital(abc);
  ESL_SQFILE *sqfp        = NULL;
  int         nseq        = 0;
  int         status;
 
  if (esl_sqfile_OpenDigital(abc, seqfile, format, NULL, &sqfp) != eslOK) esl_fatal(msg);
  while ((status = esl_sqfile_Read(sqfp, sq)) == eslOK)
    {
      /* FASTA doesn't preserve accessions. Copy it, as a hack, so Compare test succeeds*/
      if (sq->acc[0] == '\0' && esl_sq_SetAccession(sq, sqarr[nseq]->acc) != eslOK) esl_fatal(msg);
      if (esl_sq_Compare(sq, sqarr[nseq])                                 != eslOK) esl_fatal(msg);      
      nseq++;
      esl_sq_Reuse(sq);
    }
  if (status != eslEOF) esl_fatal(msg);
  if (nseq   != N)      esl_fatal(msg);

  check_geometry(mode, sqfp->bpl, sqfp->rpl, msg);

  esl_sqfile_Close(sqfp);
  esl_sq_Destroy(sq);
}

static void
utest_read_info(ESL_ALPHABET *abc, ESL_SQ **sqarr, int N, char *seqfile, int format, int mode)
{
  char       *msg         = "sqfile info read unit test failed";
  ESL_SQ     *sq          = esl_sq_CreateDigital(abc);
  ESL_SQFILE *sqfp        = NULL;
  int         nseq        = 0;
  int         status;
 
  if (esl_sqfile_OpenDigital(abc, seqfile, format, NULL, &sqfp) != eslOK) esl_fatal(msg);
  while ((status = esl_sqfile_ReadInfo(sqfp, sq)) == eslOK)
    {
      if (strcmp(sq->name,   sqarr[nseq]->name)   != 0) esl_fatal(msg);
      if (format != eslSQFILE_FASTA && 
	  strcmp(sq->acc,    sqarr[nseq]->acc)    != 0) esl_fatal(msg);
      if (strcmp(sq->desc,   sqarr[nseq]->desc)   != 0) esl_fatal(msg);
      if (strcmp(sq->source, sqarr[nseq]->source) != 0) esl_fatal(msg);
      if (sq->n     != 0)  esl_fatal(msg);
      if (sq->start != 0)  esl_fatal(msg);
      if (sq->end   != 0)  esl_fatal(msg);
      if (sq->C     != 0)  esl_fatal(msg);
      if (sq->W     != 0)  esl_fatal(msg);
      if (sq->L     != sqarr[nseq]->L)                  esl_fatal(msg);
      if (sq->roff != -1 && sqarr[nseq]->roff != -1 && sq->roff != sqarr[nseq]->roff) esl_fatal(msg);
      if (sq->doff != -1 && sqarr[nseq]->doff != -1 && sq->doff != sqarr[nseq]->doff) esl_fatal(msg);
  
      nseq++;
      esl_sq_Reuse(sq);
    }
  if (status != eslEOF) esl_fatal(msg);
  if (nseq   != N)      esl_fatal(msg);

  check_geometry(mode, sqfp->bpl, sqfp->rpl, msg);

  esl_sqfile_Close(sqfp);
  esl_sq_Destroy(sq);
}

static void
utest_read_window(ESL_ALPHABET *abc, ESL_SQ **sqarr, int N, char *seqfile, int format, int mode)
{
  char       *msg         = "sqfile window read unit test failed";
  ESL_SQ     *sq          = esl_sq_CreateDigital(abc);
  ESL_SQ     *rev         = esl_sq_CreateDigital(abc);
  ESL_SQFILE *sqfp        = NULL;
  int         nseq        = 0;
  int         C           = 10;
  int         W           = 50;
  int         nres        = 0;
  int         L;
  int         wstatus;

 
  if (esl_sqfile_OpenDigital(abc, seqfile, format, NULL, &sqfp) != eslOK) esl_fatal(msg);
  while ((wstatus = esl_sqfile_ReadWindow(sqfp, C, W, sq)) == eslOK || wstatus == eslEOD)
    {
      if (wstatus == eslEOD) {
	if (W < 0) {
	  nseq++; 
	  nres = 0;
	  W    = -W;
	  esl_sq_Reuse(sq); 
	  esl_sq_Reuse(rev);
	} else       {
	  /* reverse complement */
	  nres = 0;
	  W    = -W; 	
	  esl_sq_Copy(sqarr[nseq], rev);
	  esl_sq_ReverseComplement(rev);
	}
	continue;
      }

      nres += sq->W;
      if (strcmp(sq->name,   sqarr[nseq]->name)   != 0) esl_fatal(msg);
      if (format != eslSQFILE_FASTA && 
	  strcmp(sq->acc,    sqarr[nseq]->acc)    != 0) esl_fatal(msg);
      if (strcmp(sq->desc,   sqarr[nseq]->desc)   != 0) esl_fatal(msg);

      L = sqfp->L;

      if (W > 0) {
	/* Forward strand coord checks */
	if (L   != nres)                                esl_fatal(msg);
	if (sq->start != nres - sq->n + 1)              esl_fatal(msg);
	if (sq->end   != nres)                          esl_fatal(msg);
	if (sq->C != 0 && sq->C != C)                   esl_fatal(msg);
	if (sq->n != sq->C+sq->W)                       esl_fatal(msg);
	if (sq->start+sq->n-1 > sqarr[nseq]->L)         esl_fatal(msg);
	if (wstatus == eslEOD && sq->L != L)            esl_fatal(msg);
	if (memcmp(sq->dsq + 1, sqarr[nseq]->dsq + sq->start, sq->C+sq->W) != 0) esl_fatal(msg);
      } else {
	/* Reverse strand coord checks */
	if (L    != -1)                                 esl_fatal(msg);
	if (sq->start  != sq->L - nres + sq->W + sq->C) esl_fatal(msg);
	if (sq->end    != sq->L - nres + 1)             esl_fatal(msg);
	if (sq->C != 0 && sq->C != C)                   esl_fatal(msg);
	if (sq->start-sq->n+1 < 1)                      esl_fatal(msg);
	if (wstatus == eslEOD && sq->end != 1)          esl_fatal(msg);
	if (memcmp(sq->dsq + 1, rev->dsq + (sq->L - sq->start + 1), sq->C+sq->W) != 0) esl_fatal(msg);
      }
    }

  check_geometry(mode, sqfp->bpl, sqfp->rpl, msg);

  if (wstatus != eslEOF) esl_fatal(msg);
  if (nseq    != N)      esl_fatal(msg);
  esl_sqfile_Close(sqfp);
  esl_sq_Destroy(rev);
  esl_sq_Destroy(sq);
}

static void
utest_fetch_subseq(ESL_RANDOMNESS *r, ESL_ALPHABET *abc, ESL_SQ **sqarr, int N, char *seqfile, char *ssifile, int format)
{
  char       *msg         = "sqfile subseq read unit test failure";
  ESL_SQ     *sq          = esl_sq_CreateDigital(abc);
  ESL_SQFILE *sqfp        = NULL;
  int         i;
  int         ntest       = 32;
  char       *source;
  int         start;
  int         end;

  if (esl_sqfile_OpenDigital(abc, seqfile, format, NULL, &sqfp) != eslOK) esl_fatal(msg);
  if (esl_sqfile_OpenSSI(sqfp, ssifile)                         != eslOK) esl_fatal(msg);
  while (ntest--) 
    {
      i      = esl_rnd_Roll(r, N);
      source = sqarr[i]->name; 
      if (sqarr[i]->L == 0) continue;   // Don't try to fetch from empty sequences.
      
      do {
	start = esl_rnd_Roll(r, sqarr[i]->n) + 1;
	end   = esl_rnd_Roll(r, sqarr[i]->n) + 1;
      } while (start > end);

      if (esl_sqfile_FetchSubseq(sqfp, source, start, end, sq)        != eslOK) esl_fatal(msg);
      if (memcmp(&(sqarr[i]->dsq[start]), &sq->dsq[1], end-start+1) != 0)     esl_fatal(msg);
      
      esl_sq_Reuse(sq);
    }

  esl_sqfile_Close(sqfp);
  esl_sq_Destroy(sq);
}


/* utest_subseq_geometry()
 *
 * A file only qualifies for bpl/rpl subseq indexing if every sequence
 * line in it is bpl,rpl - except that the last line of a record may be
 * shorter, and (when bpl=rpl+1, single residue resolution) no line may
 * hold anything but residues and its newline. Check that we detect
 * violations wherever they hide: in a record with only one sequence
 * line (which has no nonterminal line to be compared against); in the
 * first record, before bpl,rpl have been set at all; and on a final
 * line with no terminating newline. Fetches from such a file are
 * silently corrupted if we get this wrong.
 */
static void
utest_subseq_geometry(void)
{
  char *msg = "sqfile subseq geometry unit test failed";
  struct { char *fasta; int bpl; int rpl; } trial[] = {
    /* uniform 10 residues/line, shorter last line in each record: valid, residue resolution */
    { ">a\nACGTACGTAC\nACGTACGTAC\nAC\n>b\nACGTACGTAC\nACGT\n",               11, 10 },
    /* a record on one line, longer than rpl */
    { ">a\nACGTACGTAC\nACGTACGTAC\nAC\n>b\nACGTACGTACACGTACGTACACGT\n",        0,  0 },
    /* ... and the same, before bpl,rpl have been set by any other record */
    { ">b\nACGTACGTACACGTACGTACACGT\n>a\nACGTACGTAC\nACGTACGTAC\nAC\n",        0,  0 },
    /* a final line longer than bpl, with no terminating newline */
    { ">a\nACGTACGTAC\nACGTACGTAC\nAC\n>b\nACGTACGTAC\nACGTACGTACACGT",        0,  0 },
    /* a space on a last line, which makes bpl=rpl+1 misleading; rpl stays valid, bpl doesn't */
    { ">a\nACGTACGTAC\nACGTACGTAC\nAC\n>b\nACGTACGTAC\nAC GT\n",               0, 10 },
    /* ... and the same, before bpl,rpl have been set */
    { ">b\nAC GT\n>a\nACGTACGTAC\nACGTACGTAC\nAC\n",                           0, 10 },
    /* ... and the same, with no terminating newline */
    { ">a\nACGTACGTAC\nACGTACGTAC\nAC\n>b\nACGTACGTAC\nAC GT",                 0, 10 },
  };
  int         ntrials = sizeof(trial) / sizeof(trial[0]);
  char        tmpfile[32];
  FILE       *fp   = NULL;
  ESL_SQFILE *sqfp = NULL;
  ESL_SQ     *sq   = esl_sq_Create();
  int         i;
  int         status;

  for (i = 0; i < ntrials; i++)
    {
      strcpy(tmpfile, "esltmpXXXXXX");
      if (esl_tmpfile_named(tmpfile, &fp) != eslOK) esl_fatal("failed to make tmpfile");
      fputs(trial[i].fasta, fp);
      fclose(fp);

      if (esl_sqfile_Open(tmpfile, eslSQFILE_FASTA, NULL, &sqfp) != eslOK) esl_fatal(msg);
      while ((status = esl_sqfile_ReadInfo(sqfp, sq)) == eslOK) esl_sq_Reuse(sq);
      if (status != eslEOF)                     esl_fatal("%s: trial %d", msg, i);
      if (sqfp->bpl != trial[i].bpl) esl_fatal("%s: trial %d, bpl %d not %d", msg, i, sqfp->bpl, trial[i].bpl);
      if (sqfp->rpl != trial[i].rpl) esl_fatal("%s: trial %d, rpl %d not %d", msg, i, sqfp->rpl, trial[i].rpl);

      esl_sqfile_Close(sqfp);
      remove(tmpfile);
    }
  esl_sq_Destroy(sq);
}


/* Write the sequences out to a tmpfile in chosen <format>;
 * read them back and make sure they're the same.
 * reposition to beginning, read and check again.
 *
 * The sequences in <sqarr> are in digital mode.
 */
static void
utest_write(ESL_ALPHABET *abc, ESL_SQ **sqarr, int N, int format)
{
  char       *msg         = "sqfile write unit test failure";
  char        tmpfile[32] = "esltmpXXXXXX";
  ESL_SQFILE *sqfp        = NULL;
  ESL_SQ     *sq          = esl_sq_CreateDigital(abc);
  FILE       *fp          = NULL;
  int         iterations  = 2;	/* 2: reposition and read again */
  int         i;
  int         require_nonzero_length = FALSE;

  if (esl_sqfile_IsAlignment(format)) require_nonzero_length = TRUE;

  if (esl_tmpfile_named(tmpfile, &fp) != eslOK) esl_fatal(msg);
  for (i = 0; i < N; i++)
    if (! require_nonzero_length || sqarr[i]->L > 0)
      esl_sqfile_Write(fp, sqarr[i], format, FALSE);
  fclose(fp);

  if (esl_sqfile_OpenDigital(abc, tmpfile, format, NULL, &sqfp)           != eslOK)  esl_fatal(msg);
  while (iterations--)
    {
      for (i = 0; i < N; i++)
	{
          if (require_nonzero_length && sqarr[i]->L == 0) continue;
	  if (esl_sqfile_Read(sqfp, sq)                                     != eslOK)  esl_fatal(msg);
	  if (strcmp(sqarr[i]->name,   sq->name)                          != 0)      esl_fatal(msg);
	  if (sqarr[i]->L                                                 !=  sq->L) esl_fatal(msg);
	  if (memcmp(sqarr[i]->dsq, sq->dsq, sizeof(ESL_DSQ) * (sq->L+2)) != 0)      esl_fatal(msg);
	  esl_sq_Reuse(sq);
	}
      esl_sqfile_Position(sqfp, 0); /* rewind and make sure we get same reads again */
    }
  esl_sqfile_Close(sqfp);
  esl_sq_Destroy(sq);
  remove(tmpfile);
}


/* utest_guess_mechanics()
 * SRE H3/70, 8 Apr 17
 *
 * Related to EPN bugfix a61ee23: esl_sqfile_GuessAlphabet() segfaults
 * when file contains 1 seq, file is >4096 bytes, seq is <4000
 * residues, because of a fault in the mechanics of sqfile with
 * is_recording TRUE and is_linebased FALSE.
 *
 * This unit test exercises those mechanics, the original bug and
 * more. It is *not* testing GuessAlphabet() itself. The DNA sequences
 * in <sqarr> are so dirty, their alphabet cannot be reliably
 * detected. This unit test is hunting segfaults, not even looking at
 * the return status of _GuessAlphabet().
 */
static void
utest_guess_mechanics(ESL_ALPHABET *abc, ESL_SQ **sqarr, int N)
{
  char       *msg         = "sqfile guess_mechanics unit test failure";
  char        tmpfile[32];
  FILE       *fp;          
  ESL_SQFILE *sqfp;
  int         i;
  int         alphatype;

  for (i = 0; i < N; i++)  // for each individual sequence in <sqarr>, one at a time:
    {
      strcpy(tmpfile, "esltmpXXXXXX");
      if (esl_tmpfile_named(tmpfile, &fp)                        != eslOK) esl_fatal(msg);
      if (esl_sqfile_Write(fp, sqarr[i], eslSQFILE_FASTA, FALSE) != eslOK) esl_fatal(msg);
      fclose(fp);

      if (esl_sqfile_Open(tmpfile, eslSQFILE_FASTA, NULL, &sqfp) != eslOK) esl_fatal(msg);

      esl_sqfile_GuessAlphabet(sqfp, &alphatype);
      // generally, the sequences are so dirty, GuessAlphabet() won't make a guess.
      // we're hunting segfaults in this utest.

      esl_sqfile_Close(sqfp);
      remove(tmpfile);
    }
}

/* utest_guess_empty_seq()
 * ML, 9 Oct 21
 *
 * Make sure that esl_sqfile_GuessAlphabet() returns eslNOALPHABET when
 * it tries to guess the alphabet on files containing only empty sequences.
 *
 * Related to bugfix 441a4d3: esl_sqfile_GuessAlphabet() did not handle
 * the case where esl_sqfile_ReadWindow() would return eslEOD on empty
 * sequences, and returned an error instead of eslENOALPHABET.
 */
static void
utest_guess_empty_seq()
{
  char       *msg         = "sqfile guess_empty_seq unit test failure";
  char        tmpfile[32];
  ESL_SQ*     seqs[2];
  FILE       *fp;
  ESL_SQFILE *sqfp;
  int         alphatype;

  if ((seqs[0] = esl_sq_CreateFrom("seqs0", "", NULL, NULL, NULL)) == NULL) esl_fatal(msg);
  if ((seqs[1] = esl_sq_CreateFrom("seqs1", "", NULL, NULL, NULL)) == NULL) esl_fatal(msg);

  strcpy(tmpfile, "esltmpXXXXXX");
  if (esl_tmpfile_named(tmpfile, &fp)                     != eslOK) esl_fatal(msg);
  if (esl_sqfile_Write(fp, seqs[0], eslSQFILE_FASTA, FALSE) != eslOK) esl_fatal(msg);
  if (esl_sqfile_Write(fp, seqs[1], eslSQFILE_FASTA, FALSE) != eslOK) esl_fatal(msg);
  fclose(fp);

  if (esl_sqfile_Open(tmpfile, eslSQFILE_FASTA, NULL, &sqfp) != eslOK) esl_fatal(msg);
  if (esl_sqfile_GuessAlphabet(sqfp, &alphatype) != eslENOALPHABET)    esl_fatal(msg);
  esl_sqfile_Close(sqfp);
  remove(tmpfile);

  esl_sq_Destroy(seqs[0]);
  esl_sq_Destroy(seqs[1]);
}


/* utest_long_first_line()
 *
 * Reads one-sequence files whose first line is just shorter than,
 * exactly, or just longer than one or two input blocks
 * (eslSQFILE_READBUFSIZE), counting its newline. The first line goes
 * through the line-based branch of loadbuf() when the format is being
 * guessed, and when the format is a line-based one (EMBL, GenBank).
 * loadbuf() used to grow <sqfp->buf> only once after it found the
 * newline, so a first line of exactly eslSQFILE_READBUFSIZE bytes left
 * no room for the terminal \0, and it wrote one byte past the end of
 * the buffer [Easel issue #86].
 *
 * That overflow is silent in a normal build. This test catches it only
 * when Easel is built with --enable-asan (or run under valgrind).
 */
static void
utest_long_first_line(ESL_ALPHABET *abc)
{
  char        msg[256];
  int         fmt[3]  = { eslSQFILE_FASTA, eslSQFILE_EMBL, eslSQFILE_GENBANK };
  int         tlen[6] = {   eslSQFILE_READBUFSIZE-1,   eslSQFILE_READBUFSIZE,   eslSQFILE_READBUFSIZE+1,
                          2*eslSQFILE_READBUFSIZE-1, 2*eslSQFILE_READBUFSIZE, 2*eslSQFILE_READBUFSIZE+1 };
  char       *name    = "longline";
  char       *seq     = "ACGTACGT";
  char       *pad     = NULL;
  char        tmpfile[32];
  FILE       *fp      = NULL;
  ESL_SQFILE *sqfp    = NULL;
  ESL_SQ     *sq      = esl_sq_CreateDigital(abc);
  ESL_DSQ    *dsq     = NULL;
  int         npad    = 0;
  int         f, t, do_guess;

  if ((pad = malloc(sizeof(char) * (2*eslSQFILE_READBUFSIZE+2))) == NULL) esl_fatal("malloc failed");
  memset(pad, 'x', 2*eslSQFILE_READBUFSIZE+1);
  pad[2*eslSQFILE_READBUFSIZE+1] = '\0';
  if (esl_dsq_Build(abc, seq, &dsq) != eslOK) esl_fatal("failed to digitize test seq");

  for (f = 0; f < 3; f++)
    for (t = 0; t < 6; t++)
      {
        /* Write the file. Its first line is tlen[t] bytes including \n: a header with <name>, padded with x's. */
        strcpy(tmpfile, "esltmpXXXXXX");
        if (esl_tmpfile_named(tmpfile, &fp) != eslOK) esl_fatal("failed to make tmpfile");
        switch (fmt[f]) {
        case eslSQFILE_FASTA:
          npad = tlen[t] - (int) strlen(">longline \n");
          fprintf(fp, ">%s %.*s\n", name, npad, pad);
          fprintf(fp, "%s\n", seq);
          break;
        case eslSQFILE_EMBL:
          npad = tlen[t] - (int) strlen("ID   longline; \n");
          fprintf(fp, "ID   %s; %.*s\n", name, npad, pad);
          fprintf(fp, "SQ   Sequence 8 BP;\n");
          fprintf(fp, "     acgtacgt                                                           8\n");
          fprintf(fp, "//\n");
          break;
        case eslSQFILE_GENBANK:
          npad = tlen[t] - (int) strlen("LOCUS       longline \n");
          fprintf(fp, "LOCUS       %s %.*s\n", name, npad, pad);
          fprintf(fp, "ORIGIN\n");
          fprintf(fp, "        1 acgtacgt\n");
          fprintf(fp, "//\n");
          break;
        }
        fclose(fp);

        /* Read it back, with the format asserted, then guessed. */
        for (do_guess = 0; do_guess < 2; do_guess++)
          {
            snprintf(msg, 256, "sqfile long_first_line unit test failed (%s %s, %d-byte first line)",
                     do_guess ? "guessed" : "asserted", esl_sqfile_DecodeFormat(fmt[f]), tlen[t]);

            if (esl_sqfile_Open(tmpfile, do_guess ? eslSQFILE_UNKNOWN : fmt[f], NULL, &sqfp) != eslOK) esl_fatal(msg);
            if (sqfp->format != fmt[f])                                       esl_fatal(msg);
            if (esl_sqfile_SetDigital(sqfp, abc)                   != eslOK)  esl_fatal(msg);
            if (esl_sqfile_Read(sqfp, sq)                          != eslOK)  esl_fatal(msg);
            if (strcmp(sq->name, name)                             != 0)      esl_fatal(msg);
            if (sq->L                                != (int64_t) strlen(seq)) esl_fatal(msg);
            if (memcmp(sq->dsq, dsq, sizeof(ESL_DSQ) * (sq->L+2))  != 0)      esl_fatal(msg);
            if (fmt[f] == eslSQFILE_FASTA && strlen(sq->desc) != (size_t) npad) esl_fatal(msg);
            esl_sq_Reuse(sq);
            if (esl_sqfile_Read(sqfp, sq)                          != eslEOF) esl_fatal(msg);
            esl_sq_Reuse(sq);
            esl_sqfile_Close(sqfp);
          }
        remove(tmpfile);
      }

  free(pad);
  free(dsq);
  esl_sq_Destroy(sq);
}


/* write_test_file()
 *
 * Write string <data> to a new named tmpfile, converting its \n line
 * endings to \r\n if <dos> is TRUE. Caller provides <tmpfile> space
 * for the tmpfile name (at least 13 chars); caller removes the file.
 */
static void
write_test_file(char *tmpfile, const char *data, int dos)
{
  FILE       *fp = NULL;
  const char *s  = NULL;

  strcpy(tmpfile, "esltmpXXXXXX");
  if (esl_tmpfile_named(tmpfile, &fp) != eslOK) esl_fatal("failed to open tmpfile");
  for (s = data; *s; s++) {
    if (dos && *s == '\n') fputc('\r', fp);
    fputc(*s, fp);
  }
  fclose(fp);
}

/* test_file_offset()
 *
 * Return the offset, in the file that write_test_file() writes from
 * <data> (with \r\n line endings if <dos> is TRUE), of the first
 * occurrence of <substr> in <data>.
 */
static int64_t
test_file_offset(const char *data, const char *substr, int dos)
{
  const char *p   = strstr(data, substr);
  const char *s   = NULL;
  int64_t     off = 0;

  if (p == NULL) esl_fatal("test_file_offset(): <substr> not found in <data>");
  for (s = data; s < p; s++) off += ((dos && *s == '\n') ? 2 : 1);
  return off;
}


/* utest_daemon()
 *
 * Reads several records from one daemon-format file, with \n and
 * with \r\n line endings.
 *
 * end_daemon() used to read one character too far when skipping past
 * the end of the // line, consuming the '>' of the next record, so
 * only the first record of a daemon input could be read.
 */
static void
utest_daemon(void)
{
  char       *msg  = "sqfile daemon unit test failed";
  char       *data = ">seq1 desc one\nACGT\nACGT\n//\n>seq2\nGGCC\n//\n>seq3 desc three\nTTAA\nTT\n//\n";
  char       *name[3] = { "seq1",     "seq2", "seq3"       };
  char       *desc[3] = { "desc one", "",     "desc three" };
  char       *seq[3]  = { "ACGTACGT", "GGCC", "TTAATT"     };
  char        tmpfile[32];
  ESL_SQFILE *sqfp = NULL;
  ESL_SQ     *sq   = esl_sq_Create();
  int         dos, i;

  for (dos = 0; dos < 2; dos++)   // dos=1: \r\n line endings
    {
      write_test_file(tmpfile, data, dos);
      if (esl_sqfile_Open(tmpfile, eslSQFILE_DAEMON, NULL, &sqfp) != eslOK) esl_fatal(msg);
      for (i = 0; i < 3; i++)
        {
          if (esl_sqfile_Read(sqfp, sq)  != eslOK) esl_fatal(msg);
          if (strcmp(sq->name, name[i])  != 0)     esl_fatal(msg);
          if (strcmp(sq->desc, desc[i])  != 0)     esl_fatal(msg);
          if (strcmp(sq->seq,  seq[i])   != 0)     esl_fatal(msg);
          esl_sq_Reuse(sq);
        }
      if (esl_sqfile_Read(sqfp, sq) != eslEOF) esl_fatal(msg);
      esl_sqfile_Close(sqfp);
      remove(tmpfile);
    }
  esl_sq_Destroy(sq);
}


/* utest_lone_cr()
 *
 * Old Mac line endings (\r alone) aren't supported. A file that uses
 * them must give a format error, not be read (FASTA, daemon, and
 * hmmpgmd used to read them) or misread. The FASTA, daemon, and
 * hmmpgmd parsers say why (we can only check that for FASTA and
 * daemon; hmmpgmd fails in esl_sqfile_Open(), which doesn't return
 * its message). Both an explicit format and format
 * autodetection are tested for FASTA. (\n and \r\n line endings are
 * tested elsewhere, in utest_daemon(), utest_linenumbers(), and
 * utest_parse().)
 */
static void
utest_lone_cr(void)
{
  char        msg[256];
  char        tmpfile[32];
  ESL_SQFILE *sqfp = NULL;
  ESL_SQ     *sq   = NULL;
  int         i, t, fmt;
  int         status;
  struct { int fmt; int explain; char *data; } test[] = {   // explain: check that the error message says \r-only line endings aren't supported
    { eslSQFILE_FASTA,   TRUE,  ">seq1 desc\rACGTACGTAC\r>seq2\rACGT\r" },
    { eslSQFILE_DAEMON,  TRUE,  ">seq1 desc\rACGTACGTAC\r//\r>seq2\rACGT\r//\r" },
    { eslSQFILE_HMMPGMD, FALSE, "#14 2 1 2 2\r>1 1\rACGTACGTAC\r>2 1\rACGT\r" },
    { eslSQFILE_EMBL,    FALSE, "ID   SEQ1; SV 1; linear; DNA; STD; UNC; 10 BP.\rAC   X00001;\rDE   seq one\r"
                                "SQ   Sequence 10 BP;\r     acgtacgtac                                                           10\r//\r" },
    { eslSQFILE_UNIPROT, FALSE, "ID   SEQ1_HUMAN              Reviewed;          10 AA.\rAC   P00001;\rDE   RecName: Full=One;\r"
                                "SQ   SEQUENCE   10 AA;  1000 MW;  0000000000000000 CRC64;\r     ACGTACGTAC\r//\r" },
    { eslSQFILE_GENBANK, FALSE, "LOCUS       SEQ1                      10 bp    DNA     linear   UNC 01-JAN-2000\rDEFINITION  seq one\r"
                                "ORIGIN\r        1 acgtacgtac\r//\r" },
  };
  int ntests = sizeof(test) / sizeof(test[0]);

  for (i = 0; i <= ntests; i++)   // i == ntests: test 0 again (FASTA), with format autodetection
    {
      t   = (i == ntests ? 0                 : i);
      fmt = (i == ntests ? eslSQFILE_UNKNOWN : test[i].fmt);

      snprintf(msg, 256, "sqfile lone_cr unit test failed (%s%s)", esl_sqfile_DecodeFormat(test[t].fmt), (i == ntests ? ", autodetected" : ""));
      write_test_file(tmpfile, test[t].data, FALSE);

      sq     = esl_sq_Create();
      status = esl_sqfile_Open(tmpfile, fmt, NULL, &sqfp);          // hmmpgmd fails here, on its # header line
      if (status == eslOK)
        {
          if (sqfp->format != test[t].fmt) esl_fatal(msg);
          while ((status = esl_sqfile_Read(sqfp, sq)) == eslOK) esl_sq_Reuse(sq);
          if (test[t].explain && strstr(sqfp->errbuf, "\\r") == NULL) esl_fatal(msg);
          esl_sqfile_Close(sqfp);
        }
      if (status != eslEFORMAT) esl_fatal(msg);

      esl_sq_Destroy(sq);
      remove(tmpfile);
    }
}


/* utest_fasta_comments()
 *
 * Lines starting with ; before the first record of a FASTA file are
 * comments, which format autodetection and the FASTA parser skip.
 *
 * Adapted from the test proposed in Easel PR #84 by <adamjohnwright>.
 */
static void
utest_fasta_comments(ESL_ALPHABET *abc)
{
  char        msg[256];
  char        tmpfile[32];
  char        longcomment[2*eslSQFILE_READBUFSIZE+8];
  char       *data = NULL;
  ESL_SQFILE *sqfp = NULL;
  ESL_SQ     *sq   = NULL;
  int64_t     roff1, roff2;
  int         dos, do_long, do_digital, do_guess;
  int         status;

  memset(longcomment, 'x', sizeof(longcomment)-1);   // a comment line that crosses input buffer boundaries
  longcomment[0]                     = ';';
  longcomment[sizeof(longcomment)-1] = '\0';

  for (dos = 0; dos < 2; dos++)
    for (do_long = 0; do_long < 2; do_long++)
      for (do_digital = 0; do_digital < 2; do_digital++)
        for (do_guess = 0; do_guess < 2; do_guess++)
          {
            snprintf(msg, 256, "sqfile fasta_comments unit test failed (%s, %s comment, %s mode, %s format)",
                     (dos ? "\\r\\n" : "\\n"), (do_long ? "long" : "short"), (do_digital ? "digital" : "text"), (do_guess ? "autodetected" : "given"));
            if (esl_sprintf(&data, ";comment\n;\n\n%s%s;~key: value\n>seq1 first\nACGT\nAC\n>seq2\nGGGG\n",
                            (do_long ? longcomment : ""), (do_long ? "\n" : "")) != eslOK) esl_fatal(msg);
            write_test_file(tmpfile, data, dos);
            roff1 = test_file_offset(data, ">seq1", dos);
            roff2 = test_file_offset(data, ">seq2", dos);

            if (do_digital) status = esl_sqfile_OpenDigital(abc, tmpfile, (do_guess ? eslSQFILE_UNKNOWN : eslSQFILE_FASTA), NULL, &sqfp);
            else            status = esl_sqfile_Open       (     tmpfile, (do_guess ? eslSQFILE_UNKNOWN : eslSQFILE_FASTA), NULL, &sqfp);
            if (status       != eslOK)           esl_fatal(msg);
            if (sqfp->format != eslSQFILE_FASTA) esl_fatal(msg);
            sq = (do_digital ? esl_sq_CreateDigital(abc) : esl_sq_Create());

            if (esl_sqfile_Read(sqfp, sq)   != eslOK)  esl_fatal(msg);
            if (strcmp(sq->name, "seq1")    != 0)      esl_fatal(msg);
            if (strcmp(sq->desc, "first")   != 0)      esl_fatal(msg);
            if (sq->n                       != 6)      esl_fatal(msg);
            if (sq->roff                    != roff1)  esl_fatal(msg);
            if (! do_digital && strcmp(sq->seq, "ACGTAC") != 0) esl_fatal(msg);
            esl_sq_Reuse(sq);

            if (esl_sqfile_Read(sqfp, sq)   != eslOK)  esl_fatal(msg);
            if (strcmp(sq->name, "seq2")    != 0)      esl_fatal(msg);
            if (sq->n                       != 4)      esl_fatal(msg);
            if (sq->roff                    != roff2)  esl_fatal(msg);
            esl_sq_Reuse(sq);

            if (esl_sqfile_Read(sqfp, sq)   != eslEOF) esl_fatal(msg);
            esl_sq_Reuse(sq);

            /* reposition to the first record, then to the start of the file */
            if (esl_sqfile_Position(sqfp, roff1) != eslOK) esl_fatal(msg);
            if (esl_sqfile_Read(sqfp, sq)        != eslOK) esl_fatal(msg);
            if (strcmp(sq->name, "seq1")         != 0)     esl_fatal(msg);
            esl_sq_Reuse(sq);
            if (esl_sqfile_Position(sqfp, 0)     != eslOK) esl_fatal(msg);
            if (esl_sqfile_Read(sqfp, sq)        != eslOK) esl_fatal(msg);
            if (strcmp(sq->name, "seq1")         != 0)     esl_fatal(msg);
            if (sq->roff                         != roff1) esl_fatal(msg);

            esl_sq_Destroy(sq);
            esl_sqfile_Close(sqfp);
            remove(tmpfile);
            free(data);
            data = NULL;
          }

  /* A file of only comments (here, with no \n at the end) has no sequences:
   * format autodetection fails, and the FASTA parser finds no records.
   */
  strcpy(msg, "sqfile fasta_comments unit test failed (comments only)");
  write_test_file(tmpfile, ";comment\n;another", FALSE);
  if (esl_sqfile_Open(tmpfile, eslSQFILE_UNKNOWN, NULL, &sqfp) != eslEFORMAT) esl_fatal(msg);
  if (esl_sqfile_Open(tmpfile, eslSQFILE_FASTA,   NULL, &sqfp) != eslOK)      esl_fatal(msg);
  sq = esl_sq_Create();
  if (esl_sqfile_Read(sqfp, sq)                                != eslEOF)     esl_fatal(msg);
  esl_sq_Destroy(sq);
  esl_sqfile_Close(sqfp);
  remove(tmpfile);

  /* After the first record, a ; line is not a comment; ; is an illegal sequence character */
  strcpy(msg, "sqfile fasta_comments unit test failed (; after first record)");
  write_test_file(tmpfile, ";comment\n>seq1\nACGT\n;not a comment\n>seq2\nGGGG\n", FALSE);
  if (esl_sqfile_Open(tmpfile, eslSQFILE_FASTA, NULL, &sqfp)   != eslOK)      esl_fatal(msg);
  sq = esl_sq_Create();
  if (esl_sqfile_Read(sqfp, sq)                                != eslEFORMAT) esl_fatal(msg);
  if (strstr(sqfp->errbuf, "illegal character ;")             == NULL)       esl_fatal(msg);
  esl_sq_Destroy(sq);
  esl_sqfile_Close(sqfp);
  remove(tmpfile);
}


/* errbuf_endswith()
 * Return TRUE if parse error message <errbuf> ends with <sfx>, such
 * as " at line: 10" or " at byte offset: 57".
 */
static int
errbuf_endswith(const char *errbuf, const char *sfx)
{
  size_t n = strlen(errbuf);
  size_t m = strlen(sfx);
  return (n >= m && strcmp(errbuf + n - m, sfx) == 0);
}

/* utest_linenumbers()
 *
 * Check that parse errors correctly report the line number where the
 * parse failure occurred; or, if the line number is unknown, the byte
 * offset.
 */
static void
utest_linenumbers(ESL_ALPHABET *abc)
{
  char          msg[256];
  char          sfx[64];
  char          tmpfile[32];
  ESL_SQFILE   *sqfp = NULL;
  ESL_SQ       *sq   = NULL;
  ESL_SQ_BLOCK *blk  = NULL;
  int           i, dos, mode, alphatype;
  int           status;
  struct { int fmt; int guessable; int expected_line; char *data; } test[] = {   // guessable: format autodetection works on it
    { eslSQFILE_FASTA,   TRUE,  10, "\n\n>seq1 desc\n\nACGTACGTAC\nACGT\n\n>seq2\nACGTACGTAC\nAC@T\n" },                  // bad residue; blank lines before and after headers
    { eslSQFILE_FASTA,   FALSE,  3, "\n\nxseq1\nACGTACGTAC\n" },                                                       // bad header, after blank lines
    { eslSQFILE_DAEMON,  FALSE,  7, ">seq1\nACGT\n//\n\n>seq2\nACGTACGTAC\nAC@T\n//\n" },                              // blank line after //
    { eslSQFILE_HMMPGMD, FALSE,  6, "#20 2 1 2 2\n>1 1\nACGTACGTAC\n>2 1\nACGTACGTAC\nAC@T\n" },
    { eslSQFILE_EMBL,    TRUE,  14, "ID   SEQ1; SV 1; linear; DNA; STD; UNC; 14 BP.\nAC   X00001;\nDE   seq one\n"
                             "FT   source          1..14\nFT                   /db_xref=\"taxon:9606\"\n"
                             "SQ   Sequence 14 BP;\n     acgtacgtac acgt                                                      14\n//\n"
                             "ID   SEQ2; SV 1; linear; DNA; STD; UNC; 14 BP.\nAC   X00002;\nDE   seq two\n"
                             "SQ   Sequence 14 BP;\n     acgtacgtac                                                           10\n"
                             "     ac@t                                                                 14\n//\n" },
    { eslSQFILE_EMBL,    TRUE,  11, "ID   SEQ1; SV 1; linear; DNA; STD; UNC; 14 BP.\nAC   X00001;\nDE   seq one\n"
                             "SQ   Sequence 14 BP;\n     acgtacgtac acgt                                                      14\n//\n"
                             "ID   SEQ2; SV 1; linear; DNA; STD; UNC; 14 BP.\nAC   X00002;\nDE   seq two\n"
                             "FT   source          1..14\nFT                   /db_xref=\"taxon:99999999999\"\n"   // taxid too large
                             "SQ   Sequence 14 BP;\n     acgtacgtac acgt                                                      14\n//\n" },
    { eslSQFILE_EMBL,    TRUE,  10, "ID   SEQ1; SV 1; linear; DNA; STD; UNC; 14 BP.\nAC   X00001;\nDE   seq one\n"
                             "SQ   Sequence 14 BP;\n     acgtacgtac acgt                                                      14\n//\n"
                             "ID   SEQ2; SV 1; linear; DNA; STD; UNC; 14 BP.\nAC   X00002;\nDE   no SQ line\n//\n" },  // EOF looking for SQ: reported at last line
    { eslSQFILE_UNIPROT, TRUE,  12, "ID   SEQ1_HUMAN              Reviewed;          14 AA.\nAC   P00001;\nDE   RecName: Full=One;\nOX   NCBI_TaxID=9606;\n"
                             "SQ   SEQUENCE   14 AA;  1400 MW;  0000000000000000 CRC64;\n     ACGTACGTAC ACGT\n//\n"
                             "ID   SEQ2_HUMAN              Reviewed;          14 AA.\nAC   P00002;\n"
                             "SQ   SEQUENCE   14 AA;  1400 MW;  0000000000000000 CRC64;\n     ACGTACGTAC\n     AC@T\n//\n" },
    { eslSQFILE_UNIPROT, TRUE,   8, "ID   SEQ1_HUMAN              Reviewed;          14 AA.\nAC   P00001;\nDE   RecName: Full=One;\nOX   NCBI_TaxID=9606;\n"
                             "SQ   SEQUENCE   14 AA;  1400 MW;  0000000000000000 CRC64;\n     ACGTACGTAC ACGT\n//\n"
                             "ID   SEQ2_HUMAN              Bogus;             14 AA.\nAC   P00002;\n" },                     // bad ID line data class
    { eslSQFILE_GENBANK, TRUE,  13, "LOCUS       SEQ1                      14 bp    DNA     linear   UNC 01-JAN-2000\nDEFINITION  seq one\n"
                             "FEATURES             Location/Qualifiers\n     source          1..14\n                     /db_xref=\"taxon:9606\"\n"
                             "ORIGIN\n        1 acgtacgtac acgt\n//\n"
                             "LOCUS       SEQ2                      14 bp    DNA     linear   UNC 01-JAN-2000\nDEFINITION  seq two\n"
                             "ORIGIN\n        1 acgtacgtac\n       11 ac@t\n//\n" },
    { eslSQFILE_GENBANK, TRUE,  10, "LOCUS       SEQ1                      14 bp    DNA     linear   UNC 01-JAN-2000\nDEFINITION  seq one\n"
                             "ORIGIN\n        1 acgtacgtac acgt\n//\n"
                             "LOCUS       SEQ2                      14 bp    DNA     linear   UNC 01-JAN-2000\nDEFINITION  seq two\n"
                             "FEATURES             Location/Qualifiers\n     source          1..14\n"
                             "                     /db_xref=\"taxon:99999999999\"\n"                                            // taxid too large
                             "ORIGIN\n        1 acgtacgtac acgt\n//\n" },
    { eslSQFILE_DDBJ,    FALSE, 10, "LOCUS       SEQ1                      14 bp    DNA     linear   UNC 01-JAN-2000\nDEFINITION  seq one\n"
                             "ORIGIN\n        1 acgtacgtac acgt\n//\n"
                             "LOCUS       SEQ2                      14 bp    DNA     linear   UNC 01-JAN-2000\nDEFINITION  seq two\n"
                             "ORIGIN\n        1 acgtacgtac\n       11 ac@t\n//\n" },
    { eslSQFILE_FASTA,   TRUE,   7, ";~schema: x\n;~genome: y\n\n>seq1\nACGTACGTAC\n>seq2\nAC@T\n" },                          // bad residue, after comment lines
    { eslSQFILE_FASTA,   FALSE,  3, ";comment\n;\nxseq1\nACGTACGTAC\n" },                                                     // bad header, after comment lines
  };
  int ntests = sizeof(test) / sizeof(test[0]);

  for (i = 0; i < ntests; i++)
    for (dos = 0; dos < 2; dos++)
      for (mode = 0; mode < 6; mode++)    // 0 = Read(); 1 = ReadInfo(); 2 = ReadWindow(); 3 = autodetect format, Read(); 4 = autodetect, GuessAlphabet(), Read(); 5 = ReadBlock(), windowed
        {
          if ((mode == 3 || mode == 4) && ! test[i].guessable) continue;
          snprintf(msg, 256, "sqfile linenumbers unit test failed (%s, test %d, %s, mode %d)", esl_sqfile_DecodeFormat(test[i].fmt), i, (dos ? "\\r\\n" : "\\n"), mode);
          write_test_file(tmpfile, test[i].data, dos);

          if (mode == 5) status = esl_sqfile_OpenDigital(abc, tmpfile, test[i].fmt, NULL, &sqfp);                // ReadBlock()'s windowed mode needs digital DNA
          else           status = esl_sqfile_Open(tmpfile, ((mode == 3 || mode == 4) ? eslSQFILE_UNKNOWN : test[i].fmt), NULL, &sqfp);
          if (status != eslOK) esl_fatal(msg);
          if ((mode == 3 || mode == 4) && sqfp->format != test[i].fmt) esl_fatal(msg);
          sq     = esl_sq_Create();
          status = eslOK;
          if (mode == 4) status = esl_sqfile_GuessAlphabet(sqfp, &alphatype);   // may fail with the format error itself, if it's in the 1st record
          if (status == eslOK || status == eslENOALPHABET)
            {
              switch (mode) {
              case 0: case 3:
              case 4:         while ((status = esl_sqfile_Read    (sqfp, sq)) == eslOK) esl_sq_Reuse(sq); break;
              case 1:         while ((status = esl_sqfile_ReadInfo(sqfp, sq)) == eslOK) esl_sq_Reuse(sq); break;
              case 2:         while ((status = esl_sqfile_ReadWindow(sqfp, 0, 3, sq)) == eslOK || status == eslEOD)
                                if (status == eslEOD) esl_sq_Reuse(sq);
                              break;
              case 5:         blk = esl_sq_CreateDigitalBlock(10, abc);
                              while ((status = esl_sqfile_ReadBlock(sqfp, blk, 5, 10, FALSE, TRUE)) == eslOK) ;
                              esl_sq_DestroyBlock(blk);
                              break;
              }
            }
          snprintf(sfx, 64, " at line: %d", test[i].expected_line);
          if (status           != eslEFORMAT)                 esl_fatal(msg);
          if (sqfp->linenumber != test[i].expected_line)      esl_fatal(msg);
          if (! errbuf_endswith(sqfp->errbuf, sfx))           esl_fatal(msg);

          esl_sq_Destroy(sq);
          esl_sqfile_Close(sqfp);
          remove(tmpfile);
        }

  /* Test 0 (FASTA) and test 4 (EMBL), where the 2nd record has a bad residue:
   * after reading the 1st record and positioning back to the start, the line number is right;
   * after positioning to the 2nd record, the line number is unknown, and messages give the byte offset
   * of the bad residue instead.
   */
  for (i = 0; i <= 4; i += 4)
    {
      snprintf(msg, 256, "sqfile linenumbers unit test failed (%s, Position())", esl_sqfile_DecodeFormat(test[i].fmt));
      write_test_file(tmpfile, test[i].data, FALSE);
      if (esl_sqfile_Open(tmpfile, test[i].fmt, NULL, &sqfp) != eslOK) esl_fatal(msg);
      sq = esl_sq_Create();
      if (esl_sqfile_Read(sqfp, sq)        != eslOK)                 esl_fatal(msg);
      if (esl_sqfile_Position(sqfp, 0)     != eslOK)                 esl_fatal(msg);
      esl_sq_Reuse(sq);
      while ((status = esl_sqfile_Read(sqfp, sq)) == eslOK) esl_sq_Reuse(sq);
      if (status                           != eslEFORMAT)            esl_fatal(msg);
      if (sqfp->linenumber                 != test[i].expected_line) esl_fatal(msg);
      esl_sq_Reuse(sq);

      if (esl_sqfile_Position(sqfp, (off_t) (strstr(test[i].data + 1, (i == 0 ? ">seq2" : "ID   SEQ2")) - test[i].data)) != eslOK) esl_fatal(msg);
      if (esl_sqfile_Read(sqfp, sq)         != eslEFORMAT) esl_fatal(msg);
      if (sqfp->linenumber                  != -1)         esl_fatal(msg);
      snprintf(sfx, 64, " at byte offset: %d", (int) (strchr(test[i].data, '@') - test[i].data));
      if (! errbuf_endswith(sqfp->errbuf, sfx))           esl_fatal("%s\n  got: %s\n  expected suffix: %s", msg, sqfp->errbuf, sfx);
      esl_sq_Destroy(sq);
      esl_sqfile_Close(sqfp);
      remove(tmpfile);
    }

  /* After reading the reverse strand of seq1 with ReadWindow(), the line number of seq2 is right. */
  strcpy(msg, "sqfile linenumbers unit test failed (reverse strand)");
  write_test_file(tmpfile, ">seq1\nACGTACGTAC\nACGT\n>seq2\nACGTACGTAC\nAC@T\n", FALSE);
  if (esl_sqfile_OpenDigital(abc, tmpfile, eslSQFILE_FASTA, NULL, &sqfp) != eslOK) esl_fatal(msg);
  sq = esl_sq_CreateDigital(abc);
  do { status = esl_sqfile_ReadWindow(sqfp, 0,  5, sq); } while (status == eslOK);   // seq1, forward
  if (status != eslEOD) esl_fatal(msg);
  do { status = esl_sqfile_ReadWindow(sqfp, 0, -5, sq); } while (status == eslOK);   // seq1, reverse
  if (status != eslEOD) esl_fatal(msg);
  esl_sq_Reuse(sq);
  if (esl_sqfile_Read(sqfp, sq) != eslEFORMAT) esl_fatal(msg);
  if (sqfp->linenumber          != 6)          esl_fatal(msg);
  esl_sq_Destroy(sq);
  esl_sqfile_Close(sqfp);
  remove(tmpfile);
}


/* utest_parse()
 *
 * esl_sqfile_Parse() on one entry in each format it supports, with a
 * short description, a description line of exactly one input block
 * (eslSQFILE_READBUFSIZE), and one more than three blocks long; and on
 * an empty buffer, which returns eslEOF.
 */
static void
utest_parse(ESL_ALPHABET *abc)
{
  char     msg[256];
  int      fmt[6]    = { eslSQFILE_EMBL, eslSQFILE_UNIPROT, eslSQFILE_GENBANK, eslSQFILE_DDBJ, eslSQFILE_FASTA, eslSQFILE_DAEMON };
  int      dlen[3]   = { 0, eslSQFILE_READBUFSIZE, 3*eslSQFILE_READBUFSIZE+7 };   // 0 = use <shortdesc>
  char    *name      = "testseq";
  char    *shortdesc = "a test sequence";
  char    *seq       = "ACGTACGTACGT";
  char    *acc       = NULL;     // expected accession: from AC line in EMBL, VERSION line in GenBank, none in FASTA or UniProt
  char    *expname   = NULL;     // expected name: <name>, except UniProt's is <db>|<acc>|<name>
  int32_t  taxid;                // expected taxid: from FT source in EMBL, FEATURES source in GenBank, else -1
  char    *desc      = NULL;
  char    *buf       = NULL;
  char    *crlf      = NULL;     // <buf> with \r\n line endings
  char    *pbuf      = NULL;     // ptr to <buf> or <crlf>
  char    *s         = NULL;
  char    *p         = NULL;
  char     empty[]   = "";
  ESL_SQ  *sq        = esl_sq_CreateDigital(abc);
  ESL_DSQ *dsq       = NULL;
  int      bufsize;
  int      f, d, dos;

  if (esl_dsq_Build(abc, seq, &dsq) != eslOK) esl_fatal("failed to digitize test seq");

  for (f = 0; f < 6; f++)
    {
      for (d = 0; d < 3; d++)
        {
          if (dlen[d] == 0) { if (esl_strdup(shortdesc, -1, &desc) != eslOK) esl_fatal("strdup failed"); }
          else {
            if ((desc = malloc(sizeof(char) * (dlen[d]+1))) == NULL) esl_fatal("malloc failed");
            memset(desc, 'x', dlen[d]);
            desc[dlen[d]] = '\0';
          }
          bufsize = strlen(desc) + 512;
          if ((buf = malloc(sizeof(char) * bufsize)) == NULL) esl_fatal("malloc failed");
          expname = name;
          taxid   = -1;
          switch (fmt[f]) {
          case eslSQFILE_UNIPROT:
            acc     = "";
            expname = "sp|P99999|testseq";
            snprintf(buf, bufsize,
                     "ID   %s                 Reviewed;          12 AA.\n"
                     "AC   P99999;\n"
                     "DE   RecName: Full=%s;\n"
                     "SQ   SEQUENCE   12 AA;  1200 MW;  0000000000000000 CRC64;\n"
                     "     ACGTACGTAC GT\n"
                     "//\n", name, desc);
            break;
          case eslSQFILE_EMBL:
            acc   = "X06347";
            taxid = 9606;
            snprintf(buf, bufsize,
                     "ID   %s; SV 1; linear; DNA; STD; UNC; 12 BP.\n"
                     "AC   %s;\n"
                     "DE   %s\n"
                     "FT   source          1..12\n"
                     "FT                   /db_xref=\"taxon:9606\"\n"
                     "SQ   Sequence 12 BP;\n"
                     "     acgtacgtac gt                                                    12\n"
                     "//\n", name, acc, desc);
            break;
          case eslSQFILE_GENBANK:
          case eslSQFILE_DDBJ:
            acc   = "AB000001.1";
            taxid = 1913581;
            snprintf(buf, bufsize,
                     "LOCUS       %s                   12 bp    DNA     linear   UNC 01-JAN-2000\n"
                     "DEFINITION  %s\n"
                     "ACCESSION   AB000001\n"
                     "VERSION     %s\n"
                     "FEATURES             Location/Qualifiers\n"
                     "     source          1..12\n"
                     "                     /db_xref=\"taxon:1913581\"\n"
                     "ORIGIN\n"
                     "        1 acgtacgtac gt\n"
                     "//\n", name, desc, acc);
            break;
          case eslSQFILE_FASTA:
            acc = "";
            snprintf(buf, bufsize, ">%s %s\nACGTACGTAC\nGT\n", name, desc);
            break;
          case eslSQFILE_DAEMON:
            acc = "";
            snprintf(buf, bufsize, ">%s %s\nACGTACGTAC\nGT\n//\n", name, desc);
            break;
          }

          if ((crlf = malloc(sizeof(char) * (2*strlen(buf)+1))) == NULL) esl_fatal("malloc failed");
          for (s = buf, p = crlf; *s; s++) { if (*s == '\n') *p++ = '\r'; *p++ = *s; }
          *p = '\0';

          for (dos = 0; dos < 2; dos++)
            {
              snprintf(msg, 256, "sqfile parse unit test failed (%s, %d-char description, %s)", esl_sqfile_DecodeFormat(fmt[f]), (int) strlen(desc), (dos ? "\\r\\n" : "\\n"));
              pbuf = (dos ? crlf : buf);

              if (esl_sqfile_Parse(pbuf, strlen(pbuf), sq, fmt[f])      != eslOK) esl_fatal(msg);
              if (strcmp(sq->name, expname)                             != 0)     esl_fatal(msg);
              if (strcmp(sq->acc,  acc)                                 != 0)     esl_fatal(msg);
              if (strcmp(sq->desc, desc)                                != 0)     esl_fatal(msg);
              if (sq->tax_id                                            != taxid) esl_fatal(msg);
              if (sq->L                                != (int64_t) strlen(seq))  esl_fatal(msg);
              if (memcmp(sq->dsq, dsq, sizeof(ESL_DSQ) * (sq->L+2))     != 0)     esl_fatal(msg);
              esl_sq_Reuse(sq);
            }

          free(crlf);
          free(buf);
          free(desc);
        }

      snprintf(msg, 256, "sqfile parse unit test failed (%s, empty buffer)", esl_sqfile_DecodeFormat(fmt[f]));
      if (esl_sqfile_Parse(empty, 0, sq, fmt[f]) != eslEOF) esl_fatal(msg);
      esl_sq_Reuse(sq);
    }

  free(dsq);
  esl_sq_Destroy(sq);
}


/* utest_open_stream()
 *
 * Tests esl_sqfile_OpenStream(), and format autodetection of both
 * unaligned and MSA formats on nonrewindable streams.
 *
 * Some helpers first:
 *   open_test_stream()
 *   close_test_stream()
 *   slurp_test_file()
 */
static FILE *
open_test_stream(char *tmpfile, int smode, char *mem, esl_pos_t n)
{
  FILE *fp = NULL;
#ifdef HAVE_POPEN
  char  cmd[64];
#endif

  switch (smode) {
  case 0: fp = fopen(tmpfile, "r"); break;
#ifdef HAVE_POPEN
  case 1: snprintf(cmd, 64, "cat %s", tmpfile); fp = popen(cmd, "r"); break;
#endif
#ifdef HAVE_FMEMOPEN
  case 2: fp = fmemopen(mem, n, "r"); break;
#endif
  }
  return fp;
}

/* After esl_sqfile_Close(), the stream must still be open and usable.
 * For a seekable stream, rewind it and reread its first byte.
 */
static void
close_test_stream(FILE *fp, int smode, int c0, char *msg)
{
  if (smode == 1) {
#ifdef HAVE_POPEN
    if (pclose(fp) == -1) esl_fatal("%s: pclose() failed", msg);
#endif
  } else {
    if (fseeko(fp, 0, SEEK_SET) != 0) esl_fatal("%s: caller's stream was closed", msg);
    if (fgetc(fp) != c0)              esl_fatal("%s: caller's stream was closed", msg);
    fclose(fp);
  }
}

/* Slurp all of <tmpfile> into a new allocation <*ret_mem> of length <*ret_n>,
 * for an fmemopen() stream.
 */
static void
slurp_test_file(char *tmpfile, char **ret_mem, esl_pos_t *ret_n)
{
  FILE     *fp  = NULL;
  char     *mem = NULL;
  esl_pos_t n;

  if ((fp = fopen(tmpfile, "r"))     == NULL) esl_fatal("failed to open %s", tmpfile);
  if (fseeko(fp, 0, SEEK_END)        != 0)    esl_fatal("fseeko() failed");
  if ((n = ftello(fp))               <= 0)    esl_fatal("ftello() failed");
  rewind(fp);
  if ((mem = malloc(sizeof(char) * n)) == NULL) esl_fatal("malloc failed");
  if (fread(mem, sizeof(char), n, fp) != (size_t) n) esl_fatal("fread() failed");
  fclose(fp);
  *ret_mem = mem;
  *ret_n   = n;
}

static void
utest_open_stream(ESL_RANDOMNESS *r, ESL_ALPHABET *abc, ESL_SQ **sqarr, int N)
{
  char        msg[256];
  int         fmt[2]      = { eslSQFILE_FASTA, eslMSAFILE_STOCKHOLM };
  char        tmpfile[32];
  FILE       *fp          = NULL;
  char       *mem         = NULL;
  esl_pos_t   n;
  ESL_SQFILE *sqfp        = NULL;
  ESL_SQ     *sq          = esl_sq_CreateDigital(abc);
  off_t      *roff        = malloc(sizeof(off_t) * N);
  int         nblank      = 2 * eslSQFILE_READBUFSIZE - 4;
  int         is_msa, smode, use_name, do_assert;
  int         expect_rewindable;
  int         f, i, j, pass;
  int         status;

  if (roff == NULL) esl_fatal("malloc failed");

  for (f = 0; f < 2; f++)
    {
      is_msa = esl_sqfile_IsAlignment(fmt[f]);

      strcpy(tmpfile, "esltmpXXXXXX");
      if (esl_tmpfile_named(tmpfile, &fp) != eslOK) esl_fatal("failed to make tmpfile");
      for (i = 0; i < nblank; i++) fputc((i % 80 == 79 || i == nblank-1) ? '\n' : ' ', fp);   // blank lines of 79 spaces, then a shorter one
      for (i = 0; i < N; i++)
        if (! is_msa || sqarr[i]->L > 0)                            // Stockholm can't hold an L=0 seq
          if (esl_sqfile_Write(fp, sqarr[i], fmt[f], FALSE) != eslOK) esl_fatal("failed to write test file");
      fclose(fp);
      slurp_test_file(tmpfile, &mem, &n);

      for (smode = 0; smode < 3; smode++)          // 0 = fopen(); 1 = popen(); 2 = fmemopen()
        for (use_name = 0; use_name < 2; use_name++)
          for (do_assert = 0; do_assert < 2; do_assert++)
            {
              snprintf(msg, 256, "sqfile OpenStream unit test failed (%s, %s, %s filename, %s format)",
                       is_msa ? "Stockholm" : "FASTA",
                       smode == 0 ? "fopen" : smode == 1 ? "popen" : "fmemopen",
                       use_name   ? "with" : "no",
                       do_assert  ? "asserted" : "autodetected");

              if ((fp = open_test_stream(tmpfile, smode, mem, n)) == NULL) continue;  // popen() or fmemopen() not available on this system
              expect_rewindable = (smode != 1 && ! is_msa);

              if (esl_sqfile_OpenStream(fp, use_name ? tmpfile : NULL, do_assert ? fmt[f] : eslSQFILE_UNKNOWN, &sqfp) != eslOK) esl_fatal(msg);
              if (sqfp->format != fmt[f])                                                     esl_fatal("%s: format %s", msg, esl_sqfile_DecodeFormat(sqfp->format));
              if (strcmp(sqfp->filename, use_name ? tmpfile : "-") != 0)                      esl_fatal(msg);
              if (esl_sqfile_IsRewindable(sqfp) != expect_rewindable)                         esl_fatal(msg);
              if (esl_sqfile_SetDigital(sqfp, abc)                != eslOK)                   esl_fatal(msg);

              for (pass = 0; pass < (expect_rewindable ? 2 : 1); pass++)   // for rewindable inputs: read, rewind, read again
                {
                  for (i = 0; i < N; i++)
                    {
                      if (is_msa && sqarr[i]->L == 0) continue;
                      if (esl_sqfile_Read(sqfp, sq)                                   != eslOK) esl_fatal(msg);
                      if (strcmp(sq->name, sqarr[i]->name)                            != 0)     esl_fatal(msg);
                      if (sq->L                                                       != sqarr[i]->L) esl_fatal(msg);
                      if (memcmp(sq->dsq, sqarr[i]->dsq, sizeof(ESL_DSQ) * (sq->L+2)) != 0)     esl_fatal(msg);
                      roff[i] = sq->roff;
                      esl_sq_Reuse(sq);
                    }
                  if (esl_sqfile_Read(sqfp, sq) != eslEOF) esl_fatal(msg);
                  esl_sq_Reuse(sq);

                  if (expect_rewindable) {
                    if (esl_sqfile_Position(sqfp, 0) != eslOK) esl_fatal(msg);
                  } else {
                    esl_exception_SetHandler(&esl_nonfatal_handler);
                    status = esl_sqfile_Position(sqfp, 0);
                    esl_exception_ResetDefaultHandler();
                    if (status != eslEINVAL) esl_fatal("%s: Position() should have refused", msg);
                  }
                }

              /* A seekable unaligned input can also be positioned to any record */
              if (expect_rewindable)
                {
                  j = esl_rnd_Roll(r, N);
                  if (esl_sqfile_Position(sqfp, roff[j])                          != eslOK) esl_fatal(msg);
                  if (esl_sqfile_Read(sqfp, sq)                                   != eslOK) esl_fatal(msg);
                  if (strcmp(sq->name, sqarr[j]->name)                            != 0)     esl_fatal(msg);
                  if (memcmp(sq->dsq, sqarr[j]->dsq, sizeof(ESL_DSQ) * (sq->L+2)) != 0)     esl_fatal(msg);
                  esl_sq_Reuse(sq);
                }

              esl_sqfile_Close(sqfp);
              close_test_stream(fp, smode, mem[0], msg);
            }

      free(mem);
      remove(tmpfile);
    }
  free(roff);
  esl_sq_Destroy(sq);
}


/* utest_open_stream_errors()
 *
 * esl_sqfile_OpenStream()'s normal errors and exceptions: an
 * unrecognized format (on both a seekable and a nonseekable stream,
 * because the failed MSA autodetection has to hand the input back to
 * the <sqfp>); an empty input; a <filename> that doesn't exist; and
 * an <fp> that isn't at position 0. In all cases, <*ret_sqfp> comes
 * back NULL, and the caller's stream is still open.
 */
static void
utest_open_stream_errors(void)
{
  char       *msg  = "sqfile OpenStream errors unit test failed";
  char        tmpfile[32];
  FILE       *fp   = NULL;
  ESL_SQFILE *sqfp = NULL;
  int         smode;
  int         i;
  int         status;

  /* Unrecognized format. Long enough that autodetectors read more than one chunk. */
  strcpy(tmpfile, "esltmpXXXXXX");
  if (esl_tmpfile_named(tmpfile, &fp) != eslOK) esl_fatal(msg);
  for (i = 0; i < 128; i++) fprintf(fp, "This is not a sequence file, line %d.\n", i);
  fclose(fp);
  for (smode = 0; smode < 2; smode++)
    {
      if ((fp = open_test_stream(tmpfile, smode, NULL, 0)) == NULL) continue;
      if (esl_sqfile_OpenStream(fp, NULL, eslSQFILE_UNKNOWN, &sqfp) != eslEFORMAT) esl_fatal(msg);
      if (sqfp != NULL) esl_fatal(msg);
      close_test_stream(fp, smode, 'T', msg);
    }

  /* <filename> doesn't exist */
  if ((fp = fopen(tmpfile, "r")) == NULL) esl_fatal(msg);
  if (esl_sqfile_OpenStream(fp, "esltmp-no-such-file", eslSQFILE_UNKNOWN, &sqfp) != eslENOTFOUND) esl_fatal(msg);
  if (sqfp != NULL) esl_fatal(msg);

  /* <fp> isn't at position 0 */
  if (fgetc(fp) != 'T') esl_fatal(msg);
  esl_exception_SetHandler(&esl_nonfatal_handler);
  status = esl_sqfile_OpenStream(fp, NULL, eslSQFILE_UNKNOWN, &sqfp);
  esl_exception_ResetDefaultHandler();
  if (status != eslEINVAL) esl_fatal(msg);
  if (sqfp   != NULL)      esl_fatal(msg);
  close_test_stream(fp, 0, 'T', msg);
  remove(tmpfile);

  /* Empty input */
  strcpy(tmpfile, "esltmpXXXXXX");
  if (esl_tmpfile_named(tmpfile, &fp) != eslOK) esl_fatal(msg);
  fclose(fp);
  for (smode = 0; smode < 2; smode++)
    {
      if ((fp = open_test_stream(tmpfile, smode, NULL, 0)) == NULL) continue;
      if (esl_sqfile_OpenStream(fp, NULL, eslSQFILE_UNKNOWN, &sqfp) != eslEFORMAT) esl_fatal(msg);
      if (sqfp != NULL) esl_fatal(msg);
      close_test_stream(fp, smode, EOF, msg);
    }
  remove(tmpfile);
}

/* utest_uniprot()
 *
 * Tests that header_uniprot() constructs <sq->name> and <sq->desc>
 * that match UniProt's FASTA name/desc line, that <sq->tax_id> gets
 * parsed from OX lines or the EMBL FT table, and that format
 * autodetection distinguishes UniProt from EMBL by the ID line (old
 * Swiss-Prot format is autodetected as EMBL).
 */
static void
utest_uniprot(void)
{
  char       *msg  = "sqfile uniprot unit test failed";
  char        tmpfile[32];
  char        buf[512];
  FILE       *fp   = NULL;
  ESL_SQFILE *sqfp = NULL;
  ESL_SQ     *sq   = esl_sq_Create();
  int64_t     wlen;
  int         i, f;
  int         status;
  char       *dat  =
    /* Contains: section and Flags: after it; wrapped GN with evidence; multiple genes; nested OS parens */
    "ID   TEST1_MUMIP             Reviewed;          20 AA.\n"
    "AC   P99991; Q99991;\n"
    "AC   Q99992;\n"
    "DT   01-JAN-2000, integrated into UniProtKB/Swiss-Prot.\n"
    "DT   01-JAN-2001, sequence version 3.\n"
    "DT   01-JAN-2002, entry version 42.\n"
    "DE   RecName: Full=Test protein 1 {ECO:0000255|HAMAP-Rule:MF_00001};\n"
    "DE            Short=TP1;\n"
    "DE   AltName: Full=Not this name;\n"
    "DE   Contains:\n"
    "DE     RecName: Full=Not this chain either;\n"
    "DE   Flags: Precursor; Fragment;\n"
    "GN   Name=tstA {ECO:0000255|HAMAP-Rule:MF_00001,\n"
    "GN   ECO:0000303|PubMed:1234567}; Synonyms=tst1; OrderedLocusNames=b0001;\n"
    "GN   and\n"
    "GN   Name=tstB;\n"
    "OS   Murine minute virus (strain MVM prototype) (MVM) (Murine minute virus\n"
    "OS   (strain MVM(p))).\n"
    "OC   Viruses.\n"
    "OX   NCBI_TaxID=648235 {ECO:0000313|EMBL:AAA00001.1};\n"
    "PE   1: Evidence at protein level;\n"
    "SQ   SEQUENCE   20 AA;  2000 MW;  0000000000000000 CRC64;\n"
    "     ACDEFGHIKL MNPQRSTVWY\n"
    "//\n"
    /* TrEMBL SubName; OrderedLocusNames preferred to ORFNames; common names removed from OS */
    "ID   Q99993_CARPT            Unreviewed;        20 AA.\n"
    "AC   Q99993;\n"
    "DT   01-JAN-2001, sequence version 1.\n"
    "DE   SubName: Full=Test protein 2 {ECO:0000313|EMBL:AAA00002.1};\n"
    "DE   SubName: Full=Not this subname;\n"
    "DE   Flags: Fragments;\n"
    "GN   ORFNames=orf2a, orf2b; OrderedLocusNames=tst_0002, tst_0003;\n"
    "OS   Cardamine pratensis (Cuckoo flower) (Alpine bitter-cress).\n"
    "OX   NCBI_TaxID=50465;\n"
    "PE   3: Inferred from homology;\n"
    "SQ   SEQUENCE   20 AA;  2000 MW;  0000000000000000 CRC64;\n"
    "     ACDEFGHIKL MNPQRSTVWY\n"
    "//\n"
    /* gene name containing ';'; OS ending in "sp."; no GN at all in the next one */
    "ID   TEST3_ARATH             Reviewed;          20 AA.\n"
    "AC   P99994;\n"
    "DT   01-JAN-2001, sequence version 2.\n"
    "DE   RecName: Full=Test protein 3, chloroplastic;\n"
    "GN   Name=PHT4;4; Synonyms=ANTR2; OrderedLocusNames=At4g00370;\n"
    "OS   Streptomyces sp.\n"
    "OX   NCBI_TaxID=1931;\n"
    "PE   1: Evidence at protein level;\n"
    "SQ   SEQUENCE   20 AA;  2000 MW;  0000000000000000 CRC64;\n"
    "     ACDEFGHIKL MNPQRSTVWY\n"
    "//\n"
    "ID   TEST4_BPPHS             Reviewed;          20 AA.\n"
    "AC   P99995;\n"
    "DT   01-JAN-2001, sequence version 1.\n"
    "DE   RecName: Full=Test protein 4;\n"
    "OS   Enterobacteria phage phiX174 (Isolate Sanger) (Bacteriophage phi-X174).\n"
    "OX   NCBI_TaxID=1217068;\n"
    "PE   1: Evidence at protein level;\n"
    "SQ   SEQUENCE   20 AA;  2000 MW;  0000000000000000 CRC64;\n"
    "     ACDEFGHIKL MNPQRSTVWY\n"
    "//\n"
    /* old format: STANDARD|PRELIMINARY; unstructured DE and GN; no OX, PE, SV */
    "ID   SNRPA_DROME    STANDARD;      PRT;    20 AA.\n"
    "AC   P43332; Q9W4D7;\n"
    "DT   01-NOV-1995 (Rel. 32, Created)\n"
    "DE   U1 small nuclear ribonucleoprotein A (U1 snRNP protein A) (U1-A) (Sex\n"
    "DE   determination protein snf).\n"
    "GN   SNF OR CG4528.\n"
    "OS   Drosophila melanogaster (Fruit fly).\n"
    "OC   Eukaryota.\n"
    "SQ   SEQUENCE   20 AA;  2000 MW;  0000000000000000 CRC64;\n"
    "     ACDEFGHIKL MNPQRSTVWY\n"
    "//\n"
    "ID   TEST6_YEAST    PRELIMINARY;   PRT;    20 AA.\n"
    "AC   Q99996;\n"
    "DE   Hypothetical protein.\n"
    "OS   Saccharomyces cerevisiae (Baker's yeast).\n"
    "SQ   SEQUENCE   20 AA;  2000 MW;  0000000000000000 CRC64;\n"
    "     ACDEFGHIKL MNPQRSTVWY\n"
    "//\n";
  int   expect_taxid[6] = { 648235, 50465, 1931, 1217068, -1, -1 };
  char *expect[6][2] = {
    { "sp|P99991|TEST1_MUMIP",  "Test protein 1 (Fragment) OS=Murine minute virus (strain MVM prototype) OX=648235 GN=tstA PE=1 SV=3" },
    { "tr|Q99993|Q99993_CARPT", "Test protein 2 (Fragments) OS=Cardamine pratensis OX=50465 GN=tst_0002 PE=3 SV=1" },
    { "sp|P99994|TEST3_ARATH",  "Test protein 3, chloroplastic OS=Streptomyces sp. OX=1931 GN=PHT4;4 PE=1 SV=2" },
    { "sp|P99995|TEST4_BPPHS",  "Test protein 4 OS=Enterobacteria phage phiX174 (Isolate Sanger) OX=1217068 PE=1 SV=1" },
    { "sp|P43332|SNRPA_DROME",  "U1 small nuclear ribonucleoprotein A (U1 snRNP protein A) (U1-A) (Sex determination protein snf) OS=Drosophila melanogaster" },
    { "tr|Q99996|TEST6_YEAST",  "Hypothetical protein OS=Saccharomyces cerevisiae" },
  };
  char *embl =
    "ID   X06347; SV 1; linear; mRNA; STD; HUM; 20 BP.\n"
    "AC   X06347;\n"
    "DE   Human mRNA for U1 small nuclear RNP-specific A protein\n"
    "FT   source          1..20\n"
    "FT                   /organism=\"Homo sapiens\"\n"
    "FT                   /db_xref=\"taxon:9606\"\n"
    "SQ   Sequence 20 BP; 5 A; 5 C; 5 G; 5 T; 0 other;\n"
    "     acgtacgtac gtacgtacgt                                                    20\n"
    "//\n";

  /* ID lines: UniProt (Reviewed, Unreviewed) vs. old Swiss-Prot and EMBL (new, old) */
  if (! idline_is_uniprot("ID   SNRPA_DROME             Reviewed;         216 AA.\n"))  esl_fatal(msg);
  if (! idline_is_uniprot("ID   Q99993_CARPT            Unreviewed;        20 AA.\n"))  esl_fatal(msg);
  if (  idline_is_uniprot("ID   SNRPA_DROME    STANDARD;      PRT;   216 AA.\n"))       esl_fatal(msg);
  if (  idline_is_uniprot("ID   X06347; SV 1; linear; mRNA; STD; HUM; 1209 BP.\n"))     esl_fatal(msg);
  if (  idline_is_uniprot("ID   HSSNRPA    standard; RNA; HUM; 1209 BP.\n"))            esl_fatal(msg);

  /* UniProt records, read with format autodetection */
  strcpy(tmpfile, "esltmpXXXXXX");
  if (esl_tmpfile_named(tmpfile, &fp) != eslOK) esl_fatal(msg);
  fputs(dat, fp);
  fclose(fp);
  if (esl_sqfile_Open(tmpfile, eslSQFILE_UNKNOWN, NULL, &sqfp) != eslOK) esl_fatal(msg);
  if (sqfp->format != eslSQFILE_UNIPROT)                                 esl_fatal(msg);
  for (i = 0; i < 6; i++)
    {
      if (esl_sqfile_Read(sqfp, sq)                != eslOK)           esl_fatal(msg);
      if (strcmp(sq->name, expect[i][0])           != 0)               esl_fatal(msg);
      if (strcmp(sq->desc, expect[i][1])           != 0)               esl_fatal(msg);
      if (sq->tax_id                               != expect_taxid[i]) esl_fatal(msg);
      if (sq->acc[0]                               != '\0')            esl_fatal(msg);
      if (strcmp(sq->seq,  "ACDEFGHIKLMNPQRSTVWY") != 0)               esl_fatal(msg);
      esl_sq_Reuse(sq);
    }
  if (esl_sqfile_Read(sqfp, sq) != eslEOF) esl_fatal(msg);

  /* <tax_id> stays set in every window of a windowed read */
  if (esl_sqfile_Position(sqfp, 0) != eslOK) esl_fatal(msg);
  for (i = 0; i < 6; i++)
    {
      for (wlen = 0; esl_sqfile_ReadWindow(sqfp, 0, 7, sq) == eslOK; wlen += sq->n)
        if (sq->tax_id != expect_taxid[i]) esl_fatal(msg);
      if (wlen != 20) esl_fatal(msg);
      esl_sq_Reuse(sq);
    }
  esl_sqfile_Close(sqfp);

  /* The EMBL parser (as in --informat embl) gets the taxids too, from the OX lines */
  if (esl_sqfile_Open(tmpfile, eslSQFILE_EMBL, NULL, &sqfp) != eslOK) esl_fatal(msg);
  for (i = 0; i < 6; i++)
    {
      if (esl_sqfile_Read(sqfp, sq) != eslOK)           esl_fatal(msg);
      if (sq->tax_id                != expect_taxid[i]) esl_fatal(msg);
      esl_sq_Reuse(sq);
    }
  esl_sqfile_Close(sqfp);
  remove(tmpfile);

  /* Taxids up to INT32_MAX parse, in either parser; larger ones are a format error */
  for (i = 0; i < 2; i++)
    {
      snprintf(buf, 512,
               "ID   TEST7_HUMAN             Reviewed;          20 AA.\n"
               "AC   P99997;\n"
               "OX   NCBI_TaxID=%s;\n"
               "SQ   SEQUENCE   20 AA;  2000 MW;  0000000000000000 CRC64;\n"
               "     ACDEFGHIKL MNPQRSTVWY\n"
               "//\n", (i == 0 ? "2147483647" : "2147483648"));
      for (f = 0; f < 2; f++)
        {
          status = esl_sqfile_Parse(buf, strlen(buf), sq, (f == 0 ? eslSQFILE_UNIPROT : eslSQFILE_EMBL));
          if (i == 0 && (status != eslOK || sq->tax_id != INT32_MAX)) esl_fatal(msg);
          if (i == 1 &&  status != eslEFORMAT)                        esl_fatal(msg);
          esl_sq_Reuse(sq);
        }
    }

  /* A record with no AC line is named by its entry name alone */
  strcpy(buf,
         "ID   TEST8_HUMAN             Reviewed;          20 AA.\n"
         "DE   RecName: Full=Test protein 8;\n"
         "SQ   SEQUENCE   20 AA;  2000 MW;  0000000000000000 CRC64;\n"
         "     ACDEFGHIKL MNPQRSTVWY\n"
         "//\n");
  if (esl_sqfile_Parse(buf, strlen(buf), sq, eslSQFILE_UNIPROT) != eslOK) esl_fatal(msg);
  if (strcmp(sq->name, "TEST8_HUMAN")      != 0)                          esl_fatal(msg);
  if (strcmp(sq->desc, "Test protein 8")   != 0)                          esl_fatal(msg);
  esl_sq_Reuse(sq);

  /* EMBL record: autodetected as EMBL, and the UniProt parser rejects it */
  strcpy(tmpfile, "esltmpXXXXXX");
  if (esl_tmpfile_named(tmpfile, &fp) != eslOK) esl_fatal(msg);
  fputs(embl, fp);
  fclose(fp);
  if (esl_sqfile_Open(tmpfile, eslSQFILE_UNKNOWN, NULL, &sqfp) != eslOK) esl_fatal(msg);
  if (sqfp->format != eslSQFILE_EMBL)                                    esl_fatal(msg);
  if (esl_sqfile_Read(sqfp, sq)                                != eslOK) esl_fatal(msg);
  if (strcmp(sq->name, "X06347") != 0 || strcmp(sq->acc, "X06347") != 0) esl_fatal(msg);
  if (sq->tax_id != 9606)                                                esl_fatal(msg);
  esl_sqfile_Close(sqfp);
  esl_sq_Reuse(sq);

  if (esl_sqfile_Open(tmpfile, eslSQFILE_UNIPROT, NULL, &sqfp) != eslOK)      esl_fatal(msg);
  if (esl_sqfile_Read(sqfp, sq)                                != eslEFORMAT) esl_fatal(msg);
  esl_sqfile_Close(sqfp);
  remove(tmpfile);

  /* Old Swiss-Prot records (the last two in <dat>): autodetected as EMBL */
  strcpy(tmpfile, "esltmpXXXXXX");
  if (esl_tmpfile_named(tmpfile, &fp) != eslOK) esl_fatal(msg);
  fputs(strstr(dat, "ID   SNRPA_DROME"), fp);
  fclose(fp);
  if (esl_sqfile_Open(tmpfile, eslSQFILE_UNKNOWN, NULL, &sqfp) != eslOK)        esl_fatal(msg);
  if (sqfp->format != eslSQFILE_EMBL)                                           esl_fatal(msg);
  if (esl_sqfile_Read(sqfp, sq)                                != eslOK)        esl_fatal(msg);
  if (strcmp(sq->name, "SNRPA_DROME") != 0 || strcmp(sq->acc, "P43332") != 0)   esl_fatal(msg);
  esl_sq_Reuse(sq);
  if (esl_sqfile_Read(sqfp, sq)                                != eslOK)        esl_fatal(msg);
  if (strcmp(sq->name, "TEST6_YEAST") != 0 || strcmp(sq->acc, "Q99996") != 0)   esl_fatal(msg);
  esl_sqfile_Close(sqfp);
  remove(tmpfile);

  esl_sq_Destroy(sq);
}


/* sq_has_seq()
 *
 * Return TRUE if the sequence in <sq> (text or digital mode) is <s>,
 * correctly terminated.
 */
static int
sq_has_seq(const ESL_SQ *sq, const char *s)
{
  int64_t i;

  if (sq->n != (int64_t) strlen(s)) return FALSE;
  if (sq->dsq == NULL)              return (strcmp(sq->seq, s) == 0);
  for (i = 0; i < sq->n; i++)
    if (sq->abc->sym[sq->dsq[i+1]] != s[i]) return FALSE;
  return (sq->dsq[sq->n+1] == eslDSQ_SENTINEL);
}


/* utest_inmap_options()
 *
 * esl_sqfile_Ignore() and esl_sqfile_AcceptAs() give the same
 * sequences in text and digital mode, with esl_sqfile_Read() and
 * esl_sqfile_ReadWindow(). A * reads as the alphabet's * in digital
 * mode.
 */
static void
utest_inmap_options(void)
{
  char          msg[256];
  char          tmpfile[32];
  char         *data      = ">seq1\nACDLKL*K\nAC1EFG\nWWW\n>seq2\nMMLM\n";
  char         *expect[2] = { "ACDK*KACXEFGWWW", "MMM" };
  char          wseq[64];             // residues collected from ReadWindow() windows
  ESL_ALPHABET *abc       = esl_alphabet_Create(eslAMINO);
  ESL_SQFILE   *sqfp      = NULL;
  ESL_SQ       *sq        = NULL;
  int           do_digital, do_window;
  int           i, nw, status;
  int64_t       j;

  write_test_file(tmpfile, data, FALSE);
  for (do_digital = 0; do_digital < 2; do_digital++)
    for (do_window = 0; do_window < 2; do_window++)
      {
        snprintf(msg, 256, "sqfile inmap options unit test failed (%s, %s)", (do_digital ? "digital" : "text"), (do_window ? "ReadWindow()" : "Read()"));

        if (do_digital) {
          if (esl_sqfile_OpenDigital(abc, tmpfile, eslSQFILE_FASTA, NULL, &sqfp) != eslOK) esl_fatal(msg);
          sq = esl_sq_CreateDigital(abc);
        } else {
          if (esl_sqfile_Open(tmpfile, eslSQFILE_FASTA, NULL, &sqfp) != eslOK) esl_fatal(msg);
          sq = esl_sq_Create();
        }
        esl_sqfile_Ignore  (sqfp, "L");
        esl_sqfile_AcceptAs(sqfp, "1", 'X');

        if (! do_window)
          {
            for (i = 0; i < 2; i++)
              {
                if (esl_sqfile_Read(sqfp, sq) != eslOK) esl_fatal(msg);
                if (! sq_has_seq(sq, expect[i]))         esl_fatal(msg);
                esl_sq_Reuse(sq);
              }
            if (esl_sqfile_Read(sqfp, sq) != eslEOF) esl_fatal(msg);
          }
        else
          {
            i  = 0;
            nw = 0;
            while ((status = esl_sqfile_ReadWindow(sqfp, 0, 4, sq)) != eslEOF)
              {
                if (status == eslEOD)
                  {
                    wseq[nw] = '\0';
                    if (i >= 2 || strcmp(wseq, expect[i]) != 0) esl_fatal(msg);
                    i++;
                    nw = 0;
                    esl_sq_Reuse(sq);
                    continue;
                  }
                if (status != eslOK || nw + sq->n >= 64) esl_fatal(msg);
                for (j = 1; j <= sq->n; j++)
                  wseq[nw++] = (do_digital ? abc->sym[sq->dsq[j]] : sq->seq[j-1]);
              }
            if (i != 2) esl_fatal(msg);
          }

        esl_sqfile_Close(sqfp);
        esl_sq_Destroy(sq);
      }
  remove(tmpfile);
  esl_alphabet_Destroy(abc);
}


/* utest_mode_mismatch()
 *
 * Reading into an <sq> whose text/digital mode or alphabet type
 * differs from the <sqfp>'s throws <eslEINVAL>, for unaligned and
 * alignment input. A digital <sq> with a different alphabet object of
 * the same type is fine.
 */
static void
utest_mode_mismatch(void)
{
  char          msg[256];
  char          tmpfile[32];
  char         *data[2]  = { ">seq1\nACDEFG\n",  "# STOCKHOLM 1.0\n\nseq1 ACDEFG\n//\n" };
  int           fmt[2]   = { eslSQFILE_FASTA,    eslMSAFILE_STOCKHOLM };
  ESL_ALPHABET *amino    = esl_alphabet_Create(eslAMINO);
  ESL_ALPHABET *amino2   = esl_alphabet_Create(eslAMINO);   // same type, different object
  ESL_ALPHABET *dna      = esl_alphabet_Create(eslDNA);
  ESL_SQFILE   *sqfp     = NULL;
  ESL_SQ       *bad[3]   = { NULL, NULL, NULL };
  ESL_SQ       *sq       = NULL;
  int           f, k;

  esl_exception_SetHandler(&esl_nonfatal_handler);
  for (f = 0; f < 2; f++)
    {
      snprintf(msg, 256, "sqfile mode mismatch unit test failed (%s)", esl_sqfile_DecodeFormat(fmt[f]));
      write_test_file(tmpfile, data[f], FALSE);

      /* bad[0] with a text mode sqfp; bad[1], bad[2] with a digital amino sqfp */
      bad[0] = esl_sq_CreateDigital(amino);
      bad[1] = esl_sq_Create();
      bad[2] = esl_sq_CreateDigital(dna);
      for (k = 0; k < 3; k++)
        {
          if (k == 0) { if (esl_sqfile_Open(tmpfile, fmt[f], NULL, &sqfp)               != eslOK) esl_fatal(msg); }
          else        { if (esl_sqfile_OpenDigital(amino, tmpfile, fmt[f], NULL, &sqfp) != eslOK) esl_fatal(msg); }
          if (esl_sqfile_Read      (sqfp, bad[k])        != eslEINVAL) esl_fatal(msg);
          if (esl_sqfile_ReadInfo  (sqfp, bad[k])        != eslEINVAL) esl_fatal(msg);
          if (esl_sqfile_ReadWindow(sqfp, 0, 10, bad[k]) != eslEINVAL) esl_fatal(msg);
          esl_sqfile_Close(sqfp);
          esl_sq_Destroy(bad[k]);
        }

      sq = esl_sq_CreateDigital(amino2);
      if (esl_sqfile_OpenDigital(amino, tmpfile, fmt[f], NULL, &sqfp) != eslOK) esl_fatal(msg);
      if (esl_sqfile_Read(sqfp, sq) != eslOK) esl_fatal(msg);
      if (strcmp(sq->name, "seq1")  != 0)     esl_fatal(msg);
      if (! sq_has_seq(sq, "ACDEFG"))         esl_fatal(msg);
      esl_sqfile_Close(sqfp);
      esl_sq_Destroy(sq);
      remove(tmpfile);
    }
  esl_exception_ResetDefaultHandler();

  esl_alphabet_Destroy(amino);
  esl_alphabet_Destroy(amino2);
  esl_alphabet_Destroy(dna);
}


/* utest_buffer_edges()
 *
 * A sequence record that ends within two bytes of the end of the
 * first input block (eslSQFILE_READBUFSIZE), on one line or on 60
 * residue lines, followed by a short one. Read in text and digital
 * mode, with esl_sqfile_Read() and esl_sqfile_Parse(), into a new
 * <sq> that has to grow to hold the long sequence.
 */
static void
utest_buffer_edges(ESL_RANDOMNESS *r, ESL_ALPHABET *abc)
{
  char        msg[256];
  char        tmpfile[32];
  char       *seq   = NULL;       // the first record's residues
  char       *data  = NULL;       // the first record, then a short second one
  char       *p     = NULL;
  ESL_SQFILE *sqfp  = NULL;
  ESL_SQ     *sq    = NULL;
  int         B     = eslSQFILE_READBUFSIZE;
  int         w, L, nbytes, i;
  int         do_digital;

  if ((seq  = malloc(sizeof(char) * (B+1)))   == NULL) esl_fatal("malloc failed");
  if ((data = malloc(sizeof(char) * (2*B+32))) == NULL) esl_fatal("malloc failed");

  for (w = 0; w < 2; w++)                     // w=0: one sequence line; w=1: 60 residues per line
    for (L = B-130; L < B; L++)
      {
        nbytes = 6 + L + (w ? (L+59)/60 : 1);   // ">seq1\n", residues, newline(s)
        if (abs(nbytes - B) > 2) continue;

        for (i = 0; i < L; i++) seq[i] = "ACGT"[esl_rnd_Roll(r, 4)];
        seq[L] = '\0';
        p = data + snprintf(data, 2*B+32, ">seq1\n");
        for (i = 0; i < L; i += (w ? 60 : L))
          p += snprintf(p, 2*B+32 - (p-data), "%.*s\n", (w ? 60 : L), seq+i);
        if (p - data != nbytes) esl_fatal("utest_buffer_edges(): bad test file construction");
        snprintf(p, 2*B+32 - (p-data), ">seq2\nACGT\n");
        write_test_file(tmpfile, data, FALSE);

        for (do_digital = 0; do_digital < 2; do_digital++)
          {
            snprintf(msg, 256, "sqfile buffer edges unit test failed (%s, L=%d, %d bytes)", (do_digital ? "digital" : "text"), L, nbytes);

            sq = (do_digital ? esl_sq_CreateDigital(abc) : esl_sq_Create());
            if (do_digital) { if (esl_sqfile_OpenDigital(abc, tmpfile, eslSQFILE_FASTA, NULL, &sqfp) != eslOK) esl_fatal(msg); }
            else            { if (esl_sqfile_Open(tmpfile, eslSQFILE_FASTA, NULL, &sqfp)             != eslOK) esl_fatal(msg); }
            if (esl_sqfile_Read(sqfp, sq)    != eslOK)  esl_fatal(msg);
            if (strcmp(sq->name, "seq1")     != 0)      esl_fatal(msg);
            if (! sq_has_seq(sq, seq))                  esl_fatal(msg);
            if (sq->eoff != nbytes-1)                   esl_fatal(msg);
            esl_sq_Reuse(sq);
            if (esl_sqfile_Read(sqfp, sq)    != eslOK)  esl_fatal(msg);
            if (strcmp(sq->name, "seq2")     != 0)      esl_fatal(msg);
            if (! sq_has_seq(sq, "ACGT"))               esl_fatal(msg);
            esl_sq_Reuse(sq);
            if (esl_sqfile_Read(sqfp, sq)    != eslEOF) esl_fatal(msg);
            esl_sqfile_Close(sqfp);
            esl_sq_Destroy(sq);

            sq = (do_digital ? esl_sq_CreateDigital(abc) : esl_sq_Create());
            if (esl_sqfile_Parse(data, nbytes, sq, eslSQFILE_FASTA) != eslOK) esl_fatal(msg);
            if (strcmp(sq->name, "seq1")                            != 0)     esl_fatal(msg);
            if (! sq_has_seq(sq, seq))                                        esl_fatal(msg);
            esl_sq_Destroy(sq);
          }
        remove(tmpfile);
      }

  free(seq);
  free(data);
}

/* Unit tests for chunked input: esl_sqfile_ReadChunk(),
 * esl_sqfile_CreateChunkParser(), and esl_sqfile_SetChunk().
 *
 * Each test reads a file serially with esl_sqfile_Read() to get the
 * expected records, then reads it in chunks, and checks that parsing
 * the chunks gives the same records in the same order, with the same
 * input offsets.
 */

/* chunktest_read_serial()
 * Read all the records in <tmpfile> with esl_sqfile_Read(), into a
 * new array <*ret_sqs> of <*ret_nseq> sequences. Return the status
 * of the last Read(): <eslEOF> normally, or <eslEFORMAT>, in which
 * case copy the error message to <opt_errbuf> if it's non-NULL.
 */
static int
chunktest_read_serial(ESL_ALPHABET *abc, char *tmpfile, int format, ESL_SQ ***ret_sqs, int *ret_nseq, char *opt_errbuf)
{
  ESL_SQFILE *sqfp   = NULL;
  ESL_SQ    **sqs    = NULL;
  int         nalloc = 16;
  int         nseq   = 0;
  int         status;

  if ((sqs = malloc(sizeof(ESL_SQ *) * nalloc)) == NULL)          esl_fatal("malloc failed");
  if (esl_sqfile_OpenDigital(abc, tmpfile, format, NULL, &sqfp) != eslOK) esl_fatal("chunked input utest: failed to open %s", tmpfile);
  while (1)
    {
      if (nseq == nalloc) {
        nalloc *= 2;
        if ((sqs = realloc(sqs, sizeof(ESL_SQ *) * nalloc)) == NULL) esl_fatal("realloc failed");
      }
      if ((sqs[nseq] = esl_sq_CreateDigital(abc)) == NULL) esl_fatal("allocation failed");
      if ((status = esl_sqfile_Read(sqfp, sqs[nseq])) != eslOK) break;
      nseq++;
    }
  esl_sq_Destroy(sqs[nseq]);
  if (opt_errbuf) strcpy(opt_errbuf, esl_sqfile_GetErrorBuf(sqfp));
  esl_sqfile_Close(sqfp);

  *ret_sqs  = sqs;
  *ret_nseq = nseq;
  return status;
}

static void
chunktest_free_sqs(ESL_SQ **sqs, int nseq)
{
  int i;
  for (i = 0; i < nseq; i++) esl_sq_Destroy(sqs[i]);
  free(sqs);
}

/* chunktest_compare()
 * Compare <sq> to the expected <exp>, including input offsets.
 */
static void
chunktest_compare(ESL_SQ *sq, ESL_SQ *exp, const char *msg)
{
  if (esl_sq_Compare(sq, exp) != eslOK) esl_fatal("%s: record %s differs", msg, exp->name);
  if (sq->roff != exp->roff || sq->hoff != exp->hoff || sq->doff != exp->doff || sq->eoff != exp->eoff)   // esl_sq_Compare() skips any that are -1
    esl_fatal("%s: offsets differ for record %s", msg, exp->name);
}

/* chunktest_read_chunks()
 * Read the rest of open <sqfp> in chunks of at least <nbytes>, parse
 * each with a chunk parser, and compare each record to the expected
 * ones, starting at <exp[*idx]>; advance <*idx> past each one. Also
 * check that chunks are contiguous, and that only the last chunk is
 * shorter than <nbytes>. Return the status of the last parse: <eslEOF> normally,
 * or <eslEFORMAT>, with the error message copied to <opt_errbuf> if
 * it's non-NULL.
 */
static int
chunktest_read_chunks(ESL_SQFILE *sqfp, int64_t nbytes, ESL_SQ **exp, int nexp, int *idx, char *opt_errbuf, const char *msg)
{
  ESL_SQFILE_CHUNK *chu       = esl_sqfile_CreateChunk();
  ESL_SQFILE       *chunkfp   = NULL;
  ESL_SQ           *sq        = esl_sq_CreateDigital(sqfp->abc);
  off_t             nextoff   = -1;
  int               was_short = FALSE;
  int               status;

  if (chu == NULL || sq == NULL)                           esl_fatal("%s: allocation failed", msg);
  if (esl_sqfile_CreateChunkParser(sqfp, &chunkfp) != eslOK) esl_fatal("%s: CreateChunkParser() failed", msg);

  while ((status = esl_sqfile_ReadChunk(sqfp, nbytes, chu)) == eslOK)
    {
      if (was_short)          esl_fatal("%s: a chunk shorter than <nbytes> wasn't the last one", msg);
      if (chu->n < nbytes)    was_short = TRUE;
      if (nextoff != -1 && chu->offset != nextoff) esl_fatal("%s: chunks aren't contiguous", msg);
      nextoff = chu->offset + chu->n;

      if (esl_sqfile_SetChunk(chunkfp, chu) != eslOK) esl_fatal("%s: SetChunk() failed", msg);
      while ((status = esl_sqfile_Read(chunkfp, sq)) == eslOK)
        {
          if (*idx >= nexp) esl_fatal("%s: more records than expected", msg);
          chunktest_compare(sq, exp[*idx], msg);
          (*idx)++;
          esl_sq_Reuse(sq);
        }
      if (status != eslEOF) break;   // a parse error: return it to the caller
    }
  if (status != eslEOF && status != eslEFORMAT) esl_fatal("%s: unexpected status %d", msg, status);
  if (opt_errbuf) strcpy(opt_errbuf, (status == eslEFORMAT ? esl_sqfile_GetErrorBuf(chunkfp) : ""));

  esl_sqfile_Close(chunkfp);
  esl_sqfile_DestroyChunk(chu);
  esl_sq_Destroy(sq);
  return status;
}

/* chunktest_open()
 * Open <tmpfile> in <format> with digital alphabet <abc>: either as a
 * file (<smode> 0), or as a nonseekable stream from a `cat` pipe
 * (<smode> 1), which returns <*ret_pfp> for the caller to pclose().
 */
static ESL_SQFILE *
chunktest_open(ESL_ALPHABET *abc, char *tmpfile, int format, int smode, FILE **ret_pfp, const char *msg)
{
  ESL_SQFILE *sqfp = NULL;
  FILE       *pfp  = NULL;

  if (smode == 0) {
    if (esl_sqfile_OpenDigital(abc, tmpfile, format, NULL, &sqfp) != eslOK) esl_fatal("%s: open failed", msg);
  } else {
    if ((pfp = open_test_stream(tmpfile, 1, NULL, 0))     == NULL)  esl_fatal("%s: popen failed", msg);
    if (esl_sqfile_OpenStream(pfp, NULL, format, &sqfp) != eslOK)  esl_fatal("%s: OpenStream failed", msg);
    if (esl_sqfile_SetDigital(sqfp, abc)                != eslOK)  esl_fatal("%s: SetDigital failed", msg);
  }
  *ret_pfp = pfp;
  return sqfp;
}

/* chunktest_write_seqlines()
 * Write <n> residues of <text> as EMBL (<is_genbank> FALSE) or GenBank sequence lines.
 */
static void
chunktest_write_seqlines(FILE *fp, const char *text, int64_t n, int is_genbank)
{
  int64_t pos, k;

  for (pos = 0; pos < n; pos += 60)
    {
      if (is_genbank) fprintf(fp, "%9" PRId64, pos+1);
      else            fputs("    ", fp);
      for (k = pos; k < n && k < pos+60; k += 10)
        fprintf(fp, " %.*s", (int) ESL_MIN(10, n-k), text+k);
      if (! is_genbank) fprintf(fp, "  %" PRId64, ESL_MIN(n, pos+60));
      fputc('\n', fp);
    }
}

/* chunktest_write_file()
 * Write the <N> sequences in <sqarr> to a new tmpfile in <format>,
 * with things that a chunk boundary must not break: blank lines
 * between records, zero-length records, and for FASTA, leading ;
 * comment lines, ragged and space-led sequence lines, records that
 * start with a > in the middle of a line or after spaces. A GenBank
 * file starts with a file header. Maybe leave off the final
 * newline. If <dos> is TRUE, use \r\n line endings. The name of the
 * new file is left in <tmpfile>.
 */
static void
chunktest_write_file(ESL_RANDOMNESS *r, ESL_SQ **sqarr, int N, int format, int dos, char *tmpfile)
{
  FILE     *fp   = NULL;
  char     *text = NULL;
  char     *mem  = NULL;
  esl_pos_t nmem;
  esl_pos_t x;
  int64_t   n, pos, w;
  int       i;

  strcpy(tmpfile, "esltmpXXXXXX");
  if (esl_tmpfile_named(tmpfile, &fp) != eslOK) esl_fatal("failed to make tmpfile");

  if (format == eslSQFILE_HMMPGMD)                             fprintf(fp, "#%d %d 1 1 1\n", N, N);
  if (format == eslSQFILE_GENBANK)                             fputs("GBTEST.SEQ          Genetic Sequence Data Bank\n                         25 December 2026\n\n    test file header\n\n", fp);
  if (format == eslSQFILE_FASTA && esl_rnd_Roll(r, 2) == 0)    fputs(";a comment\n;another comment\n\n", fp);

  for (i = 0; i < N; i++)
    {
      n = sqarr[i]->n;
      if ((text = realloc(text, sizeof(char) * (n+1))) == NULL) esl_fatal("realloc failed");
      esl_dsq_Textize(sqarr[i]->abc, sqarr[i]->dsq, n, text);

      switch (format) {
      case eslSQFILE_FASTA:
      case eslSQFILE_HMMPGMD:
        if (esl_rnd_Roll(r, 10) == 0) fputs("  ", fp);       // a record start after spaces isn't a chunk boundary
        fprintf(fp, ">%s", sqarr[i]->name);
        if (sqarr[i]->desc[0] != '\0') fprintf(fp, " %s", sqarr[i]->desc);
        fputc('\n', fp);
        for (pos = 0; pos < n; pos += w)
          {
            w = 1 + esl_rnd_Roll(r, 80);
            if (esl_rnd_Roll(r, 10) == 0) fputc(' ', fp);
            fprintf(fp, "%.*s", (int) ESL_MIN(w, n-pos), text+pos);
            if (pos + w < n && esl_rnd_Roll(r, 20) == 0) fprintf(fp, ">mid%d\n", i);   // a midline > starts a new record
            else fputc('\n', fp);
          }
        break;

      case eslSQFILE_EMBL:
        fprintf(fp, "ID   seq%d; SV 1; linear; DNA; STD; UNC; %" PRId64 " BP.\n", i, n);
        fprintf(fp, "AC   X%05d;\n", i);
        fprintf(fp, "DE   test sequence %d\n", i);
        fprintf(fp, "SQ   Sequence %" PRId64 " BP;\n", n);
        chunktest_write_seqlines(fp, text, n, FALSE);
        fputs("//\n", fp);
        break;

      case eslSQFILE_UNIPROT:
        fprintf(fp, "ID   SEQ%d_TEST              Reviewed;         %" PRId64 " AA.\n", i, n);
        fprintf(fp, "AC   P%05d;\n", i);
        fprintf(fp, "DE   RecName: Full=test sequence %d;\n", i);
        fprintf(fp, "SQ   SEQUENCE   %" PRId64 " AA;  1200 MW;  0000000000000000 CRC64;\n", n);
        chunktest_write_seqlines(fp, text, n, FALSE);
        fputs("//\n", fp);
        break;

      case eslSQFILE_GENBANK:
        fprintf(fp, "LOCUS       seq%d               %" PRId64 " bp    DNA     linear   UNC 01-JAN-2000\n", i, n);
        fprintf(fp, "DEFINITION  test sequence %d.\n", i);
        fprintf(fp, "ACCESSION   AB%06d\n", i);
        fprintf(fp, "VERSION     AB%06d.1\n", i);
        fputs("ORIGIN\n", fp);
        chunktest_write_seqlines(fp, text, n, TRUE);
        fputs("//\n", fp);
        break;

      default: esl_fatal("chunktest_write_file(): no writer for that format");
      }
      while (esl_rnd_Roll(r, 5) == 0) fputc('\n', fp);       // blank lines between records
    }
  fclose(fp);

  /* Rewrite the file, maybe without its final newline(s), and maybe with \r\n line endings. */
  slurp_test_file(tmpfile, &mem, &nmem);
  if (esl_rnd_Roll(r, 2) == 0) while (nmem > 1 && mem[nmem-1] == '\n') nmem--;
  if ((fp = fopen(tmpfile, "w")) == NULL) esl_fatal("failed to rewrite tmpfile");
  for (x = 0; x < nmem; x++) {
    if (dos && mem[x] == '\n') fputc('\r', fp);
    fputc(mem[x], fp);
  }
  fclose(fp);

  free(mem);
  free(text);
}

/* utest_chunked_files()
 * Chunked input of randomized files in each chunkable format, with
 * \n or \r\n line endings: with a range of chunk sizes; mixed with
 * Read() and Position() calls; and from a nonseekable stream.
 */
static void
utest_chunked_files(ESL_RANDOMNESS *r, ESL_ALPHABET *abc, ESL_SQ **sqarr, int N)
{
  char        msg[256];
  int         fmt[5]    = { eslSQFILE_FASTA, eslSQFILE_HMMPGMD, eslSQFILE_EMBL, eslSQFILE_UNIPROT, eslSQFILE_GENBANK };
  int64_t     nbytes[8] = { 1, 2, 7, 100, 4096, eslSQFILE_READBUFSIZE, eslSQFILE_READBUFSIZE+1, 0 };   // last one is set to file size + 1
  char        tmpfile[32];
  ESL_SQFILE *sqfp      = NULL;
  ESL_SQ     *sq        = esl_sq_CreateDigital(abc);
  ESL_SQ    **exp       = NULL;
  FILE       *pfp       = NULL;
  char       *mem       = NULL;
  esl_pos_t   nmem;
  int         nexp;
  int         f, dos, b, idx, k;

  for (f = 0; f < 5; f++)
    for (dos = 0; dos < 2; dos++)
      {
        snprintf(msg, 256, "chunked input utest failed (%s%s)", esl_sqfile_DecodeFormat(fmt[f]), dos ? ", \\r\\n" : "");
        chunktest_write_file(r, sqarr, N, fmt[f], dos, tmpfile);
        if (chunktest_read_serial(abc, tmpfile, fmt[f], &exp, &nexp, NULL) != eslEOF) esl_fatal("%s: serial read failed", msg);
        slurp_test_file(tmpfile, &mem, &nmem);
        free(mem);
        nbytes[7] = nmem + 1;

        /* Chunked reads at each chunk size */
        for (b = 0; b < 8; b++)
          {
            sqfp = chunktest_open(abc, tmpfile, fmt[f], 0, &pfp, msg);
            if (! esl_sqfile_IsChunkable(sqfp)) esl_fatal("%s: should be chunkable", msg);
            idx = 0;
            if (chunktest_read_chunks(sqfp, nbytes[b], exp, nexp, &idx, NULL, msg) != eslEOF) esl_fatal("%s: chunked read failed", msg);
            if (idx != nexp) esl_fatal("%s: chunked read got %d records, not %d", msg, idx, nexp);
            esl_sqfile_Close(sqfp);
          }

        /* Read() some records first, then read the rest in chunks;
         * rewind and read it all in chunks again; rewind, read one
         * chunk, and Read() the rest.
         */
        sqfp = chunktest_open(abc, tmpfile, fmt[f], 0, &pfp, msg);
        for (idx = 0, k = nexp / 3; idx < k; idx++)
          {
            if (esl_sqfile_Read(sqfp, sq) != eslOK) esl_fatal("%s: Read() failed", msg);
            chunktest_compare(sq, exp[idx], msg);
            esl_sq_Reuse(sq);
          }
        if (chunktest_read_chunks(sqfp, 1000, exp, nexp, &idx, NULL, msg) != eslEOF || idx != nexp) esl_fatal("%s: Read() then chunks failed", msg);

        if (esl_sqfile_Position(sqfp, 0) != eslOK) esl_fatal("%s: Position() failed", msg);
        idx = 0;
        if (chunktest_read_chunks(sqfp, 1000, exp, nexp, &idx, NULL, msg) != eslEOF || idx != nexp) esl_fatal("%s: chunks after rewind failed", msg);

        if (esl_sqfile_Position(sqfp, 0) != eslOK) esl_fatal("%s: Position() failed", msg);
        {
          ESL_SQFILE_CHUNK *chu     = esl_sqfile_CreateChunk();
          ESL_SQFILE       *chunkfp = NULL;

          if (esl_sqfile_CreateChunkParser(sqfp, &chunkfp) != eslOK) esl_fatal(msg);
          idx = 0;
          if (esl_sqfile_ReadChunk(sqfp, 1000, chu)        != eslOK) esl_fatal(msg);
          if (esl_sqfile_SetChunk(chunkfp, chu)            != eslOK) esl_fatal(msg);
          while (esl_sqfile_Read(chunkfp, sq) == eslOK) { chunktest_compare(sq, exp[idx++], msg); esl_sq_Reuse(sq); }
          while (esl_sqfile_Read(sqfp,    sq) == eslOK) { chunktest_compare(sq, exp[idx++], msg); esl_sq_Reuse(sq); }
          if (idx != nexp) esl_fatal("%s: chunk then Read() failed", msg);
          esl_sqfile_Close(chunkfp);
          esl_sqfile_DestroyChunk(chu);
        }
        esl_sqfile_Close(sqfp);

        /* Chunked read from a nonseekable stream: same records and offsets */
#ifdef HAVE_POPEN
        sqfp = chunktest_open(abc, tmpfile, fmt[f], 1, &pfp, msg);
        idx  = 0;
        if (chunktest_read_chunks(sqfp, 1000, exp, nexp, &idx, NULL, msg) != eslEOF || idx != nexp) esl_fatal("%s: chunked stream read failed", msg);
        esl_sqfile_Close(sqfp);
        pclose(pfp);
#endif

        chunktest_free_sqs(exp, nexp);
        remove(tmpfile);
      }
  esl_sq_Destroy(sq);
}

/* utest_chunked_fixtures()
 * Small hand-written files with awkward cases, read with every chunk
 * size from 1 to the file size + 1, so a chunk boundary is attempted
 * at every byte.
 */
static void
utest_chunked_fixtures(ESL_ALPHABET *abc)
{
  char        msg[256];
  struct { int fmt; const char *data; } fixture[] = {
    { eslSQFILE_FASTA,   ";comment\n;another\n\n>a desc one\nACGT AC\n\nGT\n>b\n>c x\nAC>d y\nGT\n  >e\nAAAA\n>f\nCC" },
    { eslSQFILE_HMMPGMD, "#4 4 1 1 1\n>a\nAC\n>b\n\n>c\nGT\n>d\n" },
    { eslSQFILE_EMBL,    "\nID   s1; SV 1; linear; DNA; STD; UNC; 4 BP.\nSQ   Sequence 4 BP;\n     acgt  4\n//\n\n\n"
                         "ID   s2; SV 1; linear; DNA; STD; UNC; 0 BP.\nSQ   Sequence 0 BP;\n//\n"
                         "ID   s3; SV 1; linear; DNA; STD; UNC; 2 BP.\nSQ   Sequence 2 BP;\n     gt  2\n//" },
    { eslSQFILE_GENBANK, "GBTEST.SEQ          Genetic Sequence Data Bank\n\n"
                         "LOCUS       s1   4 bp    DNA     linear   UNC 01-JAN-2000\nORIGIN\n        1 acgt\n//\n"
                         "LOCUS       s2   2 bp    DNA     linear   UNC 01-JAN-2000\nDEFINITION  two.\nORIGIN\n        1 gt\n//\n" },
  };
  int         nfixture = sizeof(fixture) / sizeof(fixture[0]);
  char        tmpfile[32];
  ESL_SQFILE *sqfp     = NULL;
  ESL_SQ    **exp      = NULL;
  FILE       *pfp      = NULL;
  char       *mem      = NULL;
  esl_pos_t   len;
  int64_t     nbytes;
  int         nexp, idx;
  int         i, dos;

  for (i = 0; i < nfixture; i++)
    for (dos = 0; dos < 2; dos++)
      {
        snprintf(msg, 256, "chunked input fixture utest failed (%s fixture %d%s)", esl_sqfile_DecodeFormat(fixture[i].fmt), i, dos ? ", \\r\\n" : "");
        write_test_file(tmpfile, fixture[i].data, dos);
        if (chunktest_read_serial(abc, tmpfile, fixture[i].fmt, &exp, &nexp, NULL) != eslEOF) esl_fatal("%s: serial read failed", msg);
        slurp_test_file(tmpfile, &mem, &len);
        free(mem);

        for (nbytes = 1; nbytes <= len+1; nbytes++)
          {
            sqfp = chunktest_open(abc, tmpfile, fixture[i].fmt, 0, &pfp, msg);
            idx  = 0;
            if (chunktest_read_chunks(sqfp, nbytes, exp, nexp, &idx, NULL, msg) != eslEOF) esl_fatal("%s: chunked read failed, nbytes=%" PRId64, msg, nbytes);
            if (idx != nexp) esl_fatal("%s: chunked read got %d records, not %d; nbytes=%" PRId64, msg, idx, nexp, nbytes);
            esl_sqfile_Close(sqfp);
          }
        chunktest_free_sqs(exp, nexp);
        remove(tmpfile);
      }
}

/* utest_stream_offsets()
 *
 * Record offsets read from a nonseekable stream (a `cat` pipe) are
 * the same as from the file, across many input buffer refills.
 * (Stream offsets used to restart near -1 at each refill, because
 * ftello() returns -1 on a pipe.)
 */
static void
utest_stream_offsets(ESL_ALPHABET *abc)
{
#ifdef HAVE_POPEN
  char        msg[] = "stream offsets utest failed";
  char        tmpfile[32];
  ESL_SQ    **exp   = NULL;
  ESL_SQ     *sq    = esl_sq_CreateDigital(abc);
  ESL_SQFILE *sqfp  = NULL;
  FILE       *fp    = NULL;
  FILE       *pfp   = NULL;
  int         nexp, i, j;

  strcpy(tmpfile, "esltmpXXXXXX");
  if (esl_tmpfile_named(tmpfile, &fp) != eslOK) esl_fatal(msg);
  for (i = 0; i < 2000; i++)                   // ~280KB: several eslSQFILE_READBUFSIZE (64KB) refills
    {
      fprintf(fp, ">seq%d description %d\n", i, i);
      for (j = 0; j < 2; j++) fprintf(fp, "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n");
    }
  fclose(fp);

  if (chunktest_read_serial(abc, tmpfile, eslSQFILE_FASTA, &exp, &nexp, NULL) != eslEOF || nexp != 2000) esl_fatal(msg);
  sqfp = chunktest_open(abc, tmpfile, eslSQFILE_FASTA, 1, &pfp, msg);
  for (i = 0; esl_sqfile_Read(sqfp, sq) == eslOK; i++)
    {
      if (i >= nexp) esl_fatal(msg);
      chunktest_compare(sq, exp[i], msg);
      esl_sq_Reuse(sq);
    }
  if (i != nexp) esl_fatal(msg);
  esl_sqfile_Close(sqfp);
  pclose(pfp);
  chunktest_free_sqs(exp, nexp);
  esl_sq_Destroy(sq);
  remove(tmpfile);
#else
  ESL_UNUSED(abc);
#endif
}

/* utest_chunked_errors()
 * A parse error in a chunk is reported as it is in a serial read,
 * with the same message. Its location is a line number in the first
 * chunk, where the chunk parser knows line numbers, and a byte offset
 * in later chunks, where it doesn't. Settings from esl_sqfile_Ignore()
 * carry over to the chunk parser. Daemon and MSA formats aren't
 * chunkable.
 */
static void
utest_chunked_errors(ESL_ALPHABET *abc)
{
  char        msg[]      = "chunked input error utest failed";
  char        badfasta[] = ">a\nACGT\n>b\nAC!GT\n>c\nAC\n";
  char        badembl[]  = "ID   s1; SV 1; linear; DNA; STD; UNC; 4 BP.\nSQ   Sequence 4 BP;\n     acgt  4\n"   // missing //
                           "ID   s2; SV 1; linear; DNA; STD; UNC; 2 BP.\nSQ   Sequence 2 BP;\n     gt  2\n//\n";
  char        daemon[]   = ">a\nACGT\n//\n";
  char        sto[]      = "# STOCKHOLM 1.0\n\nseq1 ACGT\nseq2 ACGT\n//\n";
  char        tmpfile[32];
  char        errbuf1[eslERRBUFSIZE];
  char        errbuf2[eslERRBUFSIZE];
  char        sfx[64];
  ESL_SQFILE *sqfp       = NULL;
  ESL_SQ    **exp        = NULL;
  ESL_SQ     *sq         = esl_sq_CreateDigital(abc);
  FILE       *pfp        = NULL;
  int         nexp, idx, smode;

  /* An illegal character in FASTA: one big chunk gives the same message as a serial read; one-record chunks give eslEFORMAT too */
  write_test_file(tmpfile, badfasta, FALSE);
  if (chunktest_read_serial(abc, tmpfile, eslSQFILE_FASTA, &exp, &nexp, errbuf1) != eslEFORMAT) esl_fatal(msg);
  if (nexp != 1) esl_fatal(msg);

  sqfp = chunktest_open(abc, tmpfile, eslSQFILE_FASTA, 0, &pfp, msg);
  idx  = 0;
  if (chunktest_read_chunks(sqfp, 1000, exp, nexp, &idx, errbuf2, msg) != eslEFORMAT) esl_fatal(msg);
  if (idx != 1 || strcmp(errbuf1, errbuf2) != 0) esl_fatal(msg);
  if (! errbuf_endswith(errbuf2, " at line: 4"))  esl_fatal(msg);
  esl_sqfile_Close(sqfp);

  /* One-record chunks: the bad record is in the 2nd chunk, where the line number is unknown;
   * the message gives the byte offset of the bad character instead, for a file or a stream.
   */
  snprintf(sfx, 64, " at byte offset: %d", (int) (strchr(badfasta, '!') - badfasta));
  for (smode = 0; smode < 2; smode++)
    {
#ifndef HAVE_POPEN
      if (smode == 1) continue;
#endif
      sqfp = chunktest_open(abc, tmpfile, eslSQFILE_FASTA, smode, &pfp, msg);
      idx  = 0;
      if (chunktest_read_chunks(sqfp, 1, exp, nexp, &idx, errbuf2, msg) != eslEFORMAT) esl_fatal(msg);
      if (idx != 1)                           esl_fatal(msg);
      if (! errbuf_endswith(errbuf2, sfx))    esl_fatal("%s\n  got: %s\n  expected suffix: %s", msg, errbuf2, sfx);
      esl_sqfile_Close(sqfp);
#ifdef HAVE_POPEN
      if (smode == 1) pclose(pfp);
#endif
    }
  chunktest_free_sqs(exp, nexp);

  /* Ignoring the illegal character in the reader carries over to the chunk parser */
  sqfp = chunktest_open(abc, tmpfile, eslSQFILE_FASTA, 0, &pfp, msg);
  esl_sqfile_Ignore(sqfp, "!");
  {
    ESL_SQFILE_CHUNK *chu     = esl_sqfile_CreateChunk();
    ESL_SQFILE       *chunkfp = NULL;
    int               status;

    if (esl_sqfile_CreateChunkParser(sqfp, &chunkfp) != eslOK) esl_fatal(msg);
    idx = 0;
    while (esl_sqfile_ReadChunk(sqfp, 1, chu) == eslOK)
      {
        if (esl_sqfile_SetChunk(chunkfp, chu) != eslOK) esl_fatal(msg);
        while ((status = esl_sqfile_Read(chunkfp, sq)) == eslOK)
          {
            if (idx == 1 && (strcmp(sq->name, "b") != 0 || sq->n != 4)) esl_fatal(msg);
            idx++;
            esl_sq_Reuse(sq);
          }
        if (status != eslEOF) esl_fatal(msg);
      }
    if (idx != 3) esl_fatal(msg);
    esl_sqfile_Close(chunkfp);
    esl_sqfile_DestroyChunk(chu);
  }
  esl_sqfile_Close(sqfp);
  remove(tmpfile);

  /* EMBL record missing its // terminator: parse error, whether serial or chunked. Serial reading
   * reports it at the next ID line (line 4); a one-record chunk ends before that line, so the
   * chunk parser reports an unexpected EOF at its last line (line 3).
   */
  write_test_file(tmpfile, badembl, FALSE);
  if (chunktest_read_serial(abc, tmpfile, eslSQFILE_EMBL, &exp, &nexp, errbuf1) != eslEFORMAT) esl_fatal(msg);
  if (! errbuf_endswith(errbuf1, " at line: 4")) esl_fatal("%s\n  got: %s", msg, errbuf1);
  sqfp = chunktest_open(abc, tmpfile, eslSQFILE_EMBL, 0, &pfp, msg);
  idx  = 0;
  if (chunktest_read_chunks(sqfp, 1, exp, nexp, &idx, errbuf2, msg) != eslEFORMAT) esl_fatal(msg);
  if (! errbuf_endswith(errbuf2, " at line: 3")) esl_fatal("%s\n  got: %s", msg, errbuf2);
  esl_sqfile_Close(sqfp);
  chunktest_free_sqs(exp, nexp);
  remove(tmpfile);

  /* Chunkable or not */
  write_test_file(tmpfile, daemon, FALSE);
  if (esl_sqfile_OpenDigital(abc, tmpfile, eslSQFILE_DAEMON, NULL, &sqfp) != eslOK) esl_fatal(msg);
  if (esl_sqfile_IsChunkable(sqfp))                                         esl_fatal(msg);
  esl_sqfile_Close(sqfp);
  if (esl_sqfile_OpenDigital(abc, tmpfile, eslSQFILE_FASTA, NULL, &sqfp)  != eslOK) esl_fatal(msg);
  if (! esl_sqfile_IsChunkable(sqfp))                                       esl_fatal(msg);
  {
    ESL_SQFILE *chunkfp = NULL;
    if (esl_sqfile_CreateChunkParser(sqfp, &chunkfp) != eslOK) esl_fatal(msg);
    if (esl_sqfile_IsChunkable(chunkfp))                       esl_fatal(msg);   // a chunk parser can't itself be read in chunks
    esl_sqfile_Close(chunkfp);
  }
  esl_sqfile_Close(sqfp);
  remove(tmpfile);

  write_test_file(tmpfile, sto, FALSE);
  if (esl_sqfile_OpenDigital(abc, tmpfile, eslMSAFILE_STOCKHOLM, NULL, &sqfp) != eslOK) esl_fatal(msg);
  if (esl_sqfile_IsChunkable(sqfp))                                             esl_fatal(msg);
  esl_sqfile_Close(sqfp);
  remove(tmpfile);

  esl_sq_Destroy(sq);
}


/* Unit test for esl_sqfile_ReadBlock() in long-target mode: the
 * windows it returns, read the way a threaded nucleotide search
 * (Infernal cmsearch, HMMER nhmmer) reads a target file, must be the
 * windows of the right sequences, and with <max_init_window> TRUE they
 * must be the same windows that serial ReadWindow() calls give.
 */
struct rbtest_win_s { int64_t idx, start, end, C, W, n; };

/* rbtest_write_file()
 * Write <nseq> random DNA sequences of lengths <len[]> to a new
 * tmpfile in <format> (FASTA, EMBL, or GenBank), 60 residues per line.
 */
static void
rbtest_write_file(ESL_RANDOMNESS *r, const int *len, int nseq, int format, char *tmpfile)
{
  FILE *fp   = NULL;
  char *text = NULL;
  int   i, k;

  strcpy(tmpfile, "esltmpXXXXXX");
  if (esl_tmpfile_named(tmpfile, &fp) != eslOK) esl_fatal("failed to make tmpfile");
  for (i = 0; i < nseq; i++)
    {
      if ((text = realloc(text, sizeof(char) * (len[i]+1))) == NULL) esl_fatal("realloc failed");
      for (k = 0; k < len[i]; k++) text[k] = "acgt"[esl_rnd_Roll(r, 4)];
      text[len[i]] = '\0';

      switch (format) {
      case eslSQFILE_FASTA:
        fprintf(fp, ">seq%d\n", i);
        for (k = 0; k < len[i]; k += 60) fprintf(fp, "%.*s\n", ESL_MIN(60, len[i]-k), text+k);
        break;
      case eslSQFILE_EMBL:
        fprintf(fp, "ID   seq%d; SV 1; linear; DNA; STD; UNC; %d BP.\nSQ   Sequence %d BP;\n", i, len[i], len[i]);
        chunktest_write_seqlines(fp, text, len[i], FALSE);
        fputs("//\n", fp);
        break;
      case eslSQFILE_GENBANK:
        fprintf(fp, "LOCUS       seq%d               %d bp    DNA     linear   UNC 01-JAN-2000\nORIGIN\n", i, len[i]);
        chunktest_write_seqlines(fp, text, len[i], TRUE);
        fputs("//\n", fp);
        break;
      default: esl_fatal("rbtest_write_file(): no writer for that format");
      }
    }
  fclose(fp);
  free(text);
}

/* rbtest_check_window()
 * Check window <sq>, said to be from sequence <idx>, against the
 * expected sequences <exp> read with Read(): right name, consistent
 * coords, right residues, and its new residues start right after the
 * last window of that sequence, which ended at <last_end[idx]>.
 */
static void
rbtest_check_window(ESL_SQ *sq, int64_t idx, ESL_SQ **exp, int nexp, int64_t *last_end, const char *msg)
{
  if (idx < 0 || idx >= nexp)                     esl_fatal("%s: window has seq index %" PRId64 ", out of range", msg, idx);
  if (strcmp(sq->name, exp[idx]->name) != 0)      esl_fatal("%s: window of %s has seq index %" PRId64 ", which is %s", msg, sq->name, idx, exp[idx]->name);
  if (sq->n == 0) return;                         // ReadBlock() includes zero-length records in a block
  if (sq->n != sq->end - sq->start + 1 || sq->W != sq->n - sq->C || sq->C < 0)
    esl_fatal("%s: bad coords for window of %s", msg, sq->name);
  if (sq->start + sq->C != last_end[idx] + 1)     esl_fatal("%s: window of %s isn't contiguous with the previous one", msg, sq->name);
  if (sq->end > exp[idx]->n)                      esl_fatal("%s: window of %s ends past the sequence end", msg, sq->name);
  if (memcmp(sq->dsq+1, exp[idx]->dsq + sq->start, sizeof(ESL_DSQ) * sq->n) != 0)
    esl_fatal("%s: wrong residues in window %" PRId64 "..%" PRId64 " of %s", msg, sq->start, sq->end, sq->name);
  last_end[idx] = sq->end;
}

/* rbtest_check_complete()
 * Each sequence's windows must have reached its end.
 */
static void
rbtest_check_complete(ESL_SQ **exp, int nexp, int64_t *last_end, const char *msg)
{
  int i;
  for (i = 0; i < nexp; i++)
    if (last_end[i] != exp[i]->n) esl_fatal("%s: windows of %s end at %" PRId64 ", not at its length %" PRId64, msg, exp[i]->name, last_end[i], exp[i]->n);
}

/* rbtest_serial_windows()
 * Read <tmpfile> with ReadWindow(), context <C> and window <W>, the
 * way a serial search does; check each window, and return them in
 * <*ret_win>, <*ret_nwin>.
 */
static void
rbtest_serial_windows(ESL_ALPHABET *abc, char *tmpfile, int format, int C, int W, ESL_SQ **exp, int nexp, struct rbtest_win_s **ret_win, int *ret_nwin, const char *msg)
{
  ESL_SQFILE          *sqfp     = NULL;
  ESL_SQ              *sq       = esl_sq_CreateDigital(abc);
  struct rbtest_win_s *win      = NULL;
  int64_t             *last_end = NULL;
  int64_t              idx      = 0;
  int                  nwin     = 0;
  int                  nalloc   = 0;
  int                  status;

  if ((last_end = calloc(nexp, sizeof(int64_t))) == NULL)            esl_fatal("calloc failed");
  if (esl_sqfile_OpenDigital(abc, tmpfile, format, NULL, &sqfp) != eslOK) esl_fatal("%s: open failed", msg);
  while ((status = esl_sqfile_ReadWindow(sqfp, C, W, sq)) == eslOK || status == eslEOD)
    {
      if (status == eslEOD) { idx++; esl_sq_Reuse(sq); continue; }
      rbtest_check_window(sq, idx, exp, nexp, last_end, msg);
      if (nwin == nalloc) {
        nalloc = (nalloc ? 2 * nalloc : 64);
        if ((win = realloc(win, sizeof(struct rbtest_win_s) * nalloc)) == NULL) esl_fatal("realloc failed");
      }
      win[nwin].idx = idx;   win[nwin].start = sq->start; win[nwin].end = sq->end;
      win[nwin].C   = sq->C; win[nwin].W     = sq->W;     win[nwin].n   = sq->n;
      nwin++;
    }
  if (status != eslEOF) esl_fatal("%s: serial ReadWindow() failed: %s", msg, esl_sqfile_GetErrorBuf(sqfp));
  if (idx != nexp)      esl_fatal("%s: serial ReadWindow() saw %" PRId64 " sequences, not %d", msg, idx, nexp);
  rbtest_check_complete(exp, nexp, last_end, msg);

  esl_sqfile_Close(sqfp);
  esl_sq_Destroy(sq);
  free(last_end);
  *ret_win  = win;
  *ret_nwin = nwin;
}

/* rbtest_block_windows()
 * Read <tmpfile> with ReadBlock() in long-target mode, the way
 * Infernal's cmsearch and HMMER's nhmmer threaded readers do: when a
 * block ends with an incomplete sequence, its last window goes back in
 * as the first entry of the next block, with C set to the context
 * wanted, and that entry continues the same sequence index. Check each
 * window; if <cmp_win> is non-NULL, it must also be the same as serial
 * window <cmp_win[k]> (empty records skipped).
 */
static void
rbtest_block_windows(ESL_ALPHABET *abc, char *tmpfile, int format, int C, int W, int miw, int blocksize, ESL_SQ **exp, int nexp, struct rbtest_win_s *cmp_win, int ncmp, const char *msg)
{
  ESL_SQFILE   *sqfp         = NULL;
  ESL_SQ_BLOCK *block        = esl_sq_CreateDigitalBlock(blocksize, abc);
  ESL_SQ       *tmpsq        = esl_sq_CreateDigital(abc);
  ESL_SQ       *sq           = NULL;
  int64_t      *last_end     = NULL;
  int64_t       nseqs        = 0;
  int           prv_complete = TRUE;
  int           k            = 0;
  int           i;
  int           status;

  if ((last_end = calloc(nexp, sizeof(int64_t))) == NULL)            esl_fatal("calloc failed");
  if (esl_sqfile_OpenDigital(abc, tmpfile, format, NULL, &sqfp) != eslOK) esl_fatal("%s: open failed", msg);
  block->complete = TRUE;
  while (1)
    {
      for (i = 0; i < block->count; i++) esl_sq_Reuse(block->list + i);
      if (! prv_complete) { esl_sq_Copy(tmpsq, block->list); block->complete = FALSE; block->list->C = C; }

      if ((status = esl_sqfile_ReadBlock(sqfp, block, W, -1, miw, TRUE)) != eslOK) break;
      if (! block->complete) esl_sq_Copy(block->list + (block->count-1), tmpsq);

      for (i = 0; i < block->count; i++)
        {
          sq = block->list + i;
          rbtest_check_window(sq, nseqs + i, exp, nexp, last_end, msg);
          if (cmp_win && sq->n > 0)
            {
              if (k >= ncmp) esl_fatal("%s: more windows than serial ReadWindow() gives", msg);
              if (cmp_win[k].idx != nseqs + i || cmp_win[k].start != sq->start || cmp_win[k].end != sq->end ||
                  cmp_win[k].C   != sq->C     || cmp_win[k].W     != sq->W     || cmp_win[k].n   != sq->n)
                esl_fatal("%s: window %d differs from serial ReadWindow()'s", msg, k);
              k++;
            }
        }
      nseqs       += (block->complete ? block->count : block->count-1);
      prv_complete = block->complete;
    }
  if (status != eslEOF)       esl_fatal("%s: ReadBlock() failed: %s", msg, esl_sqfile_GetErrorBuf(sqfp));
  if (nseqs != nexp)          esl_fatal("%s: ReadBlock() counted %" PRId64 " sequences, not %d", msg, nseqs, nexp);
  if (cmp_win && k != ncmp)   esl_fatal("%s: %d windows, not the %d that serial ReadWindow() gives", msg, k, ncmp);
  rbtest_check_complete(exp, nexp, last_end, msg);

  esl_sqfile_Close(sqfp);
  esl_sq_DestroyBlock(block);
  esl_sq_Destroy(tmpsq);
  free(last_end);
}

/* utest_readblock_windows()
 *
 * Long-target ReadBlock() in FASTA, EMBL and GenBank, over a range of
 * window sizes, contexts and block sizes, with <max_init_window> TRUE
 * (compared to serial ReadWindow() windows) and FALSE. Fixture 0 has a
 * record that's shorter than the request and fills the block as it
 * ends; fixture 1, at W=50, a record exactly as long as the request.
 * Both are cases where an EMBL record's end used to be missed: in the
 * first, its // wasn't consumed, so the next ReadBlock() failed; in
 * the second, its trailing coordinate made it look incomplete, so the
 * next record got the same sequence index.
 */
static void
utest_readblock_windows(ESL_RANDOMNESS *r, ESL_ALPHABET *abc)
{
  char   msg[256];
  int    fmt[]     = { eslSQFILE_FASTA, eslSQFILE_EMBL, eslSQFILE_GENBANK };
  int    len0[]    = { 30, 25, 10 };
  int    len1[]    = { 50, 120, 51, 13, 5 };
  int    len2[]    = { 50, 25, 30, 0, 60, 120, 1, 59, 61, 100, 0, 7 };
  struct { const int *len; int nseq; } fixture[] = { { len0, 3 }, { len1, 5 }, { len2, 12 } };
  int    Wv[]      = { 10, 25, 30, 50, 60, 61 };
  int    Cv[]      = { 0, 7, 30 };
  int    blocksz[] = { 3, 100 };
  char   tmpfile[32];
  ESL_SQ             **exp  = NULL;
  struct rbtest_win_s *win  = NULL;
  int    nexp, nwin;
  int    f, x, w, c, b, miw;

  for (f = 0; f < (int) (sizeof(fmt) / sizeof(int)); f++)
    for (x = 0; x < (int) (sizeof(fixture) / sizeof(fixture[0])); x++)
      {
        rbtest_write_file(r, fixture[x].len, fixture[x].nseq, fmt[f], tmpfile);
        if (chunktest_read_serial(abc, tmpfile, fmt[f], &exp, &nexp, NULL) != eslEOF || nexp != fixture[x].nseq)
          esl_fatal("ReadBlock windows utest: serial Read() failed");

        for (w = 0; w < (int) (sizeof(Wv) / sizeof(int)); w++)
          for (c = 0; c < (int) (sizeof(Cv) / sizeof(int)); c++)
            {
              snprintf(msg, 256, "ReadBlock windows utest failed (%s, fixture %d, W=%d, C=%d)", esl_sqfile_DecodeFormat(fmt[f]), x, Wv[w], Cv[c]);
              rbtest_serial_windows(abc, tmpfile, fmt[f], Cv[c], Wv[w], exp, nexp, &win, &nwin, msg);
              for (b = 0; b < (int) (sizeof(blocksz) / sizeof(int)); b++)
                for (miw = 0; miw <= 1; miw++)
                  rbtest_block_windows(abc, tmpfile, fmt[f], Cv[c], Wv[w], miw, blocksz[b], exp, nexp, (miw ? win : NULL), nwin, msg);
              free(win);
            }
        chunktest_free_sqs(exp, nexp);
        remove(tmpfile);
      }
}

#endif /*eslSQFILE_TESTDRIVE*/
/*------------------ end, unit tests ----------------------------*/



/*****************************************************************
 * 19. Test driver.
 *****************************************************************/

#ifdef eslSQFILE_TESTDRIVE
#include <esl_config.h>

#include <stdlib.h>
#include <stdio.h>
#include <string.h>

#include "easel.h"
#include "esl_getopts.h"
#include "esl_random.h"
#include "esl_randomseq.h"
#include "esl_sq.h"
#include "esl_sqfile.h"

static ESL_OPTIONS options[] = {
  /* name           type      default  env  range toggles reqs incomp  help                                       docgroup*/
  { "-h",        eslARG_NONE,   FALSE,  NULL, NULL,  NULL,  NULL, NULL, "show brief help on version and usage",             0 },
  { "-L",        eslARG_INT,   "8000",  NULL, NULL,  NULL,  NULL, NULL, "max length of test sequences",                     0 },
  { "-N",        eslARG_INT,    "100",  NULL, NULL,  NULL,  NULL, NULL, "number of test sequences",                         0 },
  { "-s",        eslARG_INT,      "0",  NULL, NULL,  NULL,  NULL, NULL, "set random number seed to <n>",                    0 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options]";
static char banner[] = "test driver for sqfile module";

int
main(int argc, char **argv)
{
  ESL_GETOPTS    *go       = esl_getopts_CreateDefaultApp(options, 0, argc, argv, banner, usage);
  ESL_ALPHABET   *abc      = esl_alphabet_Create(eslDNA); /* DNA because some chars aren't legal in IUPAC DNA */
  ESL_RANDOMNESS *r        = esl_randomness_Create(esl_opt_GetInteger(go, "-s"));
  ESL_SQ        **sqarr    = NULL;
  int             maxL     = esl_opt_GetInteger(go, "-L");
  int             N        = esl_opt_GetInteger(go, "-N");
  int             i;
  int             mode;
  char            tmpfile[32];
  char            ssifile[32];
  FILE           *fp       = NULL;
  char            c;

  fprintf(stderr, "## %s\n", argv[0]);
  fprintf(stderr, "#  rng seed = %" PRIu32 "\n", esl_randomness_GetSeed(r));

  /* Create an array of sequences we'll use for all the tests */
  synthesize_testseqs(r, abc, maxL, N, &sqarr);

  for (mode = 0; mode < 4; mode++) /* 0=ugly 1=spaced 2=normal 3=mixed*/
    {
      /* Write FASTA file to disk, and SSI index it */
      strcpy(tmpfile, "esltmpXXXXXX");
      if (esl_tmpfile_named(tmpfile, &fp) != eslOK) esl_fatal("failed to make tmpfile");
      switch (mode) {
      case 0: for (i = 0; i < N; i++) write_ugly_fasta(r, fp, sqarr[i]); break;
      case 1: for (i = 0; i < N; i++) write_spaced_fasta(fp, sqarr[i]);  break;
      case 2:
	for (i = 0; i < N; i++) {
	  c = sqarr[i]->acc[0];	/* hack: hide the accession, so digital writer doesn't write it. */
	  sqarr[i]->acc[0] = '\0';
	  esl_sqfile_Write(fp, sqarr[i], eslSQFILE_FASTA, TRUE); 
	  sqarr[i]->acc[0] = c;
	}
	break;
      case 3: for (i = 0; i < N; i++) write_mixed_fasta(r, fp, sqarr[i]); break;
      }
      fclose(fp);
      make_ssi_index(abc, tmpfile, eslSQFILE_FASTA, ssifile, mode);

      utest_read        (abc, sqarr, N, tmpfile, eslSQFILE_FASTA, mode);
      utest_read_info   (abc, sqarr, N, tmpfile, eslSQFILE_FASTA, mode);
      utest_read_window (abc, sqarr, N, tmpfile, eslSQFILE_FASTA, mode);
      utest_fetch_subseq(r, abc, sqarr, N, tmpfile, ssifile, eslSQFILE_FASTA);

      remove(tmpfile);
      remove(ssifile);
    }  

  utest_guess_mechanics(abc, sqarr, N);
  utest_subseq_geometry();
  utest_write          (abc, sqarr, N, eslMSAFILE_STOCKHOLM);
  utest_guess_empty_seq();
  utest_long_first_line(abc);
  utest_parse          (abc);
  utest_daemon();
  utest_lone_cr();
  utest_fasta_comments(abc);
  utest_linenumbers(abc);
  utest_open_stream    (r, abc, sqarr, N);
  utest_open_stream_errors();
  utest_uniprot();
  utest_inmap_options();
  utest_mode_mismatch();
  utest_buffer_edges(r, abc);
  utest_chunked_files  (r, abc, sqarr, N);
  utest_chunked_fixtures(abc);
  utest_chunked_errors (abc);
  utest_stream_offsets (abc);
  utest_readblock_windows(r, abc);

  for (i = 0; i < N; i++) esl_sq_Destroy(sqarr[i]);
  free(sqarr);
  esl_randomness_Destroy(r);
  esl_alphabet_Destroy(abc);
  esl_getopts_Destroy(go);

  fprintf(stderr, "#  status = ok\n");
  return 0;
}
#endif /*eslSQFILE_TESTDRIVE*/
/*------------------ end, test driver ---------------------------*/



/*****************************************************************
 * 20. Examples
 *****************************************************************/

/* Example 3: using esl_sqfile_Parse()
 */
#ifdef eslSQFILE_EXAMPLE3
#include "easel.h"
#include "esl_alphabet.h"
#include "esl_sq.h"
#include "esl_sqfile.h"

int
main(void)
{
  ESL_ALPHABET *abc       = NULL;
  ESL_SQ       *sq        = NULL;
  int           format    = eslSQFILE_FASTA;
  int           alphatype = eslAMINO;
  int           status;

  char *test = ">12345 TEST Test fasta buffer\n"
               "ARVAPVALPSACAPAGTQCLISGWGNTLSNGVNNPDLLQCVDAPVLSQADCEAAYPGEIT\n"
               "SSMICVGFLEGGKDSCQGDSGGPVVCNGQLQGIVSWGYGCALPDNPGVYTKVCNFVGWIQ\n"
               "DTIAAN";

  abc = esl_alphabet_Create(alphatype);
  sq  = esl_sq_CreateDigital(abc);

  status = esl_sqfile_Parse(test, strlen(test), sq, format);
  if      (status == eslEFORMAT) esl_fatal("Parse failed, invalid format");
  else if (status != eslOK)      esl_fatal("Unexpected error %d", status);

  esl_sq_Destroy(sq);
  esl_alphabet_Destroy(abc);
  return 0;
}
#endif /*eslSQFILE_EXAMPLE3*/

/* Example 2: simplest, text mode
 */
#ifdef eslSQFILE_EXAMPLE2
#include "easel.h"
#include "esl_sq.h"
#include "esl_sqfile.h"

int
main(int argc, char **argv)
{
  ESL_SQ     *sq      = esl_sq_Create();
  ESL_SQFILE *sqfp;
  int         format  = eslSQFILE_FASTA;
  char       *seqfile = argv[1];
  int         status;

  status = esl_sqfile_Open(seqfile, format, NULL, &sqfp);
  if      (status == eslENOTFOUND) esl_fatal("No such file.");
  else if (status == eslEFORMAT)   esl_fatal("Format unrecognized.");
  else if (status != eslOK)        esl_fatal("Open failed, code %d.", status);

  while ((status = esl_sqfile_Read(sqfp, sq)) == eslOK)
  {     /* use each sequence for whatever you want */
    printf("%-40s length: %8ld   desclen: %lu\n", sq->name, (long) sq->L, (unsigned long) strlen(sq->desc));
    esl_sq_Reuse(sq);
  }
  if      (status == eslEFORMAT) esl_fatal("Parse failed\n  %s", esl_sqfile_GetErrorBuf(sqfp));
  else if (status != eslEOF)     esl_fatal("Unexpected read error %d", status);
  
  esl_sq_Destroy(sq);
  esl_sqfile_Close(sqfp);
  return 0;
}
#endif /*eslSQFILE_EXAMPLE2*/


/* Example 1: standard idiom for digital seqfile reading
 */
#ifdef eslSQFILE_EXAMPLE
#include "easel.h"
#include "esl_alphabet.h"
#include "esl_getopts.h"
#include "esl_sq.h"
#include "esl_sqfile.h"

static ESL_OPTIONS options[] = {
  /* name          type       default  env  range toggles reqs incomp  help         docgroup */
 { "-h",          eslARG_NONE,  FALSE, NULL, NULL, NULL, NULL, NULL, "show brief help",    0 },
 { "--dna",       eslARG_NONE,  FALSE, NULL, NULL, NULL, NULL, NULL, "use DNA alphabet",   0 },
 { "--rna",       eslARG_NONE,  FALSE, NULL, NULL, NULL, NULL, NULL, "use RNA alphabet",   0 },
 { "--amino",     eslARG_NONE,  FALSE, NULL, NULL, NULL, NULL, NULL, "use amino alphabet", 0 },
 { "--informat",  eslARG_STRING, NULL, NULL, NULL, NULL, NULL, NULL, "set input format",   0 },
 {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options] <seqfile>";
static char banner[] = "example of reading in standard sqfile idiom, digital mode";

int
main(int argc, char **argv)
{
  ESL_GETOPTS  *go        = esl_getopts_CreateDefaultApp(options, 1, argc, argv, banner, usage);
  char         *seqfile   = esl_opt_GetArg(go, 1);
  ESL_ALPHABET *abc       = NULL;
  ESL_SQ       *sq        = NULL;
  ESL_SQFILE   *sqfp      = NULL;
  int           infmt     = eslSQFILE_UNKNOWN;
  int           alphatype = eslUNKNOWN;
  int           status;

  if (esl_opt_IsOn(go, "--informat")) {
    if ((infmt = esl_sqfile_EncodeFormat(esl_opt_GetString(go, "--informat"))) == eslSQFILE_UNKNOWN)
      esl_fatal("%s is not a valid input sequence file format for --informat", esl_opt_GetString(go, "--informat")); 
  }

  status = esl_sqfile_Open(seqfile, infmt, NULL, &sqfp);
  if      (status == eslENOTFOUND) esl_fatal("No such file.");
  else if (status == eslEFORMAT)   esl_fatal("Format couldn't be determined.");
  else if (status != eslOK)        esl_fatal("Open failed, code %d.", status);

  if      (esl_opt_GetBoolean(go, "--rna"))   alphatype = eslRNA;
  else if (esl_opt_GetBoolean(go, "--dna"))   alphatype = eslDNA;
  else if (esl_opt_GetBoolean(go, "--amino")) alphatype = eslAMINO;
  else {
    status = esl_sqfile_GuessAlphabet(sqfp, &alphatype);
    if      (status == eslENOALPHABET)  esl_fatal("Couldn't guess alphabet");
    else if (status == eslEFORMAT)      esl_fatal("Parse failed\n  %s", esl_sqfile_GetErrorBuf(sqfp));     
    else if (status == eslENODATA)      esl_fatal("Sequence file empty?");
    else if (status != eslOK)           esl_fatal("Unexpected error guessing alphabet");
  }
  abc = esl_alphabet_Create(alphatype);
  sq  = esl_sq_CreateDigital(abc);
  esl_sqfile_SetDigital(sqfp, abc);

  while ((status = esl_sqfile_Read(sqfp, sq)) == eslOK)
    {  
      esl_sqfile_Write(stdout, sq, eslSQFILE_FASTA, /*update=*/FALSE);
      esl_sq_Reuse(sq);
    }
  if      (status == eslEFORMAT) esl_fatal("Parse failed\n  %s", esl_sqfile_GetErrorBuf(sqfp));
  else if (status != eslEOF)     esl_fatal("Unexpected error %d in reading", status);
  
  esl_sqfile_Close(sqfp);
  esl_sq_Destroy(sq);
  esl_alphabet_Destroy(abc);
  esl_getopts_Destroy(go);
  return 0;
}
#endif /*eslSQFILE_EXAMPLE*/


