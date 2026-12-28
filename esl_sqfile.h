/* sqfile: unaligned sequence file i/o.
 */
#ifndef eslSQFILE_INCLUDED
#define eslSQFILE_INCLUDED
#include <esl_config.h>

#include <stdio.h>

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_msa.h"
#include "esl_msafile.h"
#include "esl_sq.h"

/* Unaligned file format codes
 * These codes are coordinated with the msafile module.
 *   - 0 is an unknown/unassigned format (eslSQFILE_UNKNOWN, eslMSAFILE_UNKNOWN)
 *   - <=100 is reserved for sqfile,  for unaligned formats
 *   - >100  is reserved for msafile, for aligned formats
 */
#define eslSQFILE_UNKNOWN      0
#define eslSQFILE_FASTA        1   // FASTA format
#define eslSQFILE_EMBL         2   // EMBL DNA sequence
#define eslSQFILE_GENBANK      3   // Genbank DNA sequence
#define eslSQFILE_DDBJ         4   // DDBJ (currently identical to GenBank parser)
#define eslSQFILE_UNIPROT      5   // UniProtKB .dat flatfile (Swiss-Prot, TrEMBL)
                            // 6 was eslSQFILE_NCBI, NCBI blast db, v4, single file; now removed
#define eslSQFILE_DAEMON       7   // Farrar format, hmmpgmd queries: fasta + // terminator 
#define eslSQFILE_HMMPGMD      8   // Farrar hmmpgmd database format: fasta + # header 
#define eslSQFILE_FMINDEX      9   // Pressed FM-index format used in HMMER

/* Codes for <sqfp->mode>
 * 
 * _FILE:       An actual file on disk (the usual case).
 *              <sqfp->filename> is the full path to the file.
 *              Suffix of <sqfp->filename> is used in format guessing.
 *              <sqfp->fp> is that filename, fopen()'ed.
 *              Random access with ftello()/fseeko() works on unaligned files, but not MSAs; is_seekable = TRUE | FALSE
 *              Can be closed and reopened to rewind.
 *
 * _STREAM:     Either stdin, via a "-" filename to _Open(); or caller-supplied <fp>, "opened" with _OpenStream()
 *              <sqfp->filename> is "-"
 *              No suffix-based format guessing.
 *              Caller owns <sqfp->fp>; not closed by _Close().
 *              Random access with ftello()/fseeko() may be possible for some _OpenStream() fp's of unaligned files: is_seekable = TRUE | FALSE.
 *              Cannot be closed and reopened to rewind.
 *
 * _GZIP:       <sqfp->filename> is the full path to file, and it's a gzipp'ed file ending in a ".gz" suffix.
 *              Penultimate suffix (before the .gz) is used in format guessing.
 *              <sqfp->fp> is a `gzip -dc` output pipe from that input file.
 *              No random access; is_seekable = FALSE.
 *              Cannot be closed and reopened to rewind. (Though we could add this someday if we need it.)
 *
 * _FILESTREAM: an <fp> "opened" with _OpenStream() that corresponds to an actual file's contents.
 *              <sqfp->filename> is the full path to a file that could have been opened with _Open().
 *              Suffix of <sqfp->filename> is used in format guessing.
 *              <sqfp->fp> is the stream. Caller owns it; not closed by _Close().
 *              Random access with ftello()/fseeko() should be possible for unaligned files, but may not be, depending on how the caller created <fp>: is_seekable = TRUE | FALSE.
 *              Cannot be closed and reopened to rewind, because caller owns <sqfp->fp>.
 *
 * _MEM:        <sqfp->filename> is "[]".
 *              No suffix-based format guessing.
 *              <sqfp->fp> is NULL.
 *              Only used for single-sequence unaligned seqfiles, within esl_sqfile_Parse()
 *              Random access isn't needed, so is_seekable = FALSE; but would be easy to add.
 *              Rewinding isn't needed either; but would be easy to add.
 */
#define eslSQFILE_UNSET      0
#define eslSQFILE_FILE       1
#define eslSQFILE_STREAM     2
#define eslSQFILE_GZIP       3
#define eslSQFILE_FILESTREAM 4
#define eslSQFILE_MEM        5


/* eslSQFILE_READBUFSIZE is the fixed size of a block to bring in at one time,
 * in character-based (fread()) parsers (like the FASTA parser).
 */
#define eslSQFILE_READBUFSIZE  65536

/* eslSQFILE_BLOCK_MAXRES is the total # of residues in a block of protein seqs
 * or a window of DNA (with long_target on), specifically in _ReadBlock().
 */
#define eslSQFILE_BLOCK_MAXRES (1024 * 1024)


/* ESL_SQFILE:
 * An open sequence file for reading.
 */
typedef struct esl_sqfile_s {
  char *filename;	       // path to file that was opened. "-" for stdin or unnamed stream, "[]" for eslSQFILE_MEM
  FILE *fp;           	       // open file ptr
  char  errbuf[eslERRBUFSIZE]; // parse error mesg.  size must match msa.h

  int   mode;                  // eslSQFILE_{UNSET | FILE | STREAM | GZIP | FILESTREAM | MEM}
  int   is_seekable;           // TRUE if we can random access the stream with ftello()/fseeko()

  int   do_digital;	       // TRUE if we're reading in digital mode
  const ESL_ALPHABET *abc;     // valid in digital mode; NULL in text mode 

  /* Format-specific configuration
   */
  int     format;	       // Format code of this file
  ESL_DSQ inmap[128];	       // an input map, 0..127
  int     is_linebased;	       // TRUE for fgets() parsers; FALSE for fread()
  int     eof_is_ok;	       // TRUE if record can end on EOF
  int    (*parse_header)(struct esl_sqfile_s *, ESL_SQ *sq);
  int    (*parse_end)   (struct esl_sqfile_s *, ESL_SQ *sq); 
  const char *recstart;        // line prefix that starts a record, for chunked input; NULL if format can't be read in chunks

  /* All input first gets buffered in memory; this gives us enough
   * recall to use Guess*() functions even in nonrewindable streams
   */
  char    *mem;		       // buffered input
  int      allocm;	       // <mem> size, multiples of eslSQFILE_READBUFSIZE
  int      mn;		       // number of chars in <mem> (up to allocm)
  int      mpos;	       // pos of next <buf> to load from <mem>
  off_t    moff;	       // disk offset to start of <mem>
  int      is_recording;       // TRUE if we need to keep buffering more; FALSE if we aren't recording yet but we can; -1 if we've already read too far to record

  /* Input is either character-based [fread()] or line-based [esl_fgets()]
   */
  char    *buf;		      // buffer for fread() or fgets() input
  off_t    boff;	      // disk offset to start of buffer
  int      balloc;	      // allocated size of buf
  int      nc;		      // #chars in buf (usually full, less at EOF)
  int      bpos;	      // current position in the buffer (0..nc-1)
  int64_t  L;		      // #residues seen so far in current seq
  int64_t  linenumber;	      // What line of the file  (1..N; -1=unknown)
  off_t    bookmark_offset;   // bookmark fwd position before reversing...
  int64_t  bookmark_linenum;  // in both linenumber and disk offset

  /* MSA files can be read as sequential seq files.
   */
  ESL_MSAFILE  *afp;	      // open ESL_MSAFILE for reading
  ESL_MSA      *msa;	      // preloaded alignment to draw seqs from
  int           idx;	      // index of next seq to return, 0..nseq-1

  /* SSI indexes allow fast random access of records in a seq file
   */
  char    *ssifile;          // path to expected SSI index file
  int      rpl;              // residues per line in file; -1=unset 0=inval
  int      bpl;              // bytes per line in file; -1=unset, 0=inval
  int      currpl;           // residues on current line (-1=unknown)
  int      curbpl;           // bytes on current line    (-1=unknown)
  int      prvrpl;           // residues on previous line
  int      prvbpl;           // bytes on previous line
  int      maxrpl;           // max residues on any seq line so far
  int      maxbpl;           // max bytes on any seq line so far
  int      maxgap;           // max nonresidues (e.g. spaces) on any seq line so far
  ESL_SSI *ssi;              // open ESL_SSI index, or NULL if none
} ESL_SQFILE;


/* ESL_SQFILE_CHUNK
 * 
 * A chunk of raw input from a reader ESL_SQFILE, containing one or
 * more complete records, for parsing with a separate chunk parser
 * ESL_SQFILE.
 *
 * The "chunked" parallel implementation is described in esl_sqfile.md.
 */
typedef struct {
  char    *mem;         // raw input bytes: one or more complete records
  int64_t  n;           // number of bytes in <mem>; 0 means EOF
  int64_t  nalloc;      // allocated size of <mem>
  off_t    offset;      // input offset of mem[0]; only meaningful for seekable inputs
  int64_t  linenumber;  // line number of mem[0] in the input (1..); -1 if unknown
} ESL_SQFILE_CHUNK;


/* ESL_SQCACHE:
 * A entire database cached into memory.
 */
typedef struct esl_sqcache_s {
  char               *filename;    /* Name of file (for diagnostics)              */
  int                 format;      /* Format code of this file                    */

  const ESL_ALPHABET *abc;         /* alphabet for database                       */

  uint32_t            seq_count;   /* number of sequences                         */
  uint64_t            res_count;   /* number of residues                          */
  uint32_t            max_seq;     /* longest sequence                            */

  ESL_SQ             *sq_list;     /* list of cached sequences [0 .. seq_count-1] */

  void               *residue_mem; /* memory holding the residues                 */
  void               *header_mem;  /* memory holding the header strings           */

  uint64_t            res_size;    /* size of residue memory allocation           */
  uint64_t            hdr_size;    /* size of header memory allocation            */
} ESL_SQCACHE;


extern int   esl_sqfile_Open(const char *filename, int fmt, const char *env, ESL_SQFILE **ret_sqfp);
extern int   esl_sqfile_OpenDigital(const ESL_ALPHABET *abc, const char *filename, int format, const char *env, ESL_SQFILE **ret_sqfp);
extern int   esl_sqfile_SetDigital(ESL_SQFILE *sqfp, const ESL_ALPHABET *abc);
extern int   esl_sqfile_OpenStream(FILE *fp, const char *filename, int format, ESL_SQFILE **ret_sqfp);
extern void  esl_sqfile_Close(ESL_SQFILE *sqfp);

extern int   esl_sqfile_GuessAlphabet(ESL_SQFILE *sqfp, int *ret_type);

extern int   esl_sqfile_Read      (ESL_SQFILE *sqfp, ESL_SQ *sq);
extern int   esl_sqfile_ReadInfo  (ESL_SQFILE *sqfp, ESL_SQ *sq);
extern int   esl_sqfile_ReadWindow(ESL_SQFILE *sqfp, int C, int W, ESL_SQ *sq);
extern int   esl_sqfile_ReadBlock (ESL_SQFILE *sqfp, ESL_SQ_BLOCK *sqBlock, int max_residues, int max_sequences, int max_init_window, int long_target);
extern int   esl_sqfile_Parse     (char *buffer, int size, ESL_SQ *sq, int format);

extern ESL_SQFILE_CHUNK *esl_sqfile_CreateChunk(void);
extern void              esl_sqfile_DestroyChunk(ESL_SQFILE_CHUNK *chu);
extern int               esl_sqfile_IsChunkable(const ESL_SQFILE *sqfp);
extern int               esl_sqfile_ReadChunk(ESL_SQFILE *sqfp, int64_t nbytes, ESL_SQFILE_CHUNK *chu);
extern int               esl_sqfile_CreateChunkParser(const ESL_SQFILE *sqfp, ESL_SQFILE **ret_chunkfp);
extern int               esl_sqfile_SetChunk(ESL_SQFILE *chunkfp, const ESL_SQFILE_CHUNK *chu);

extern int   esl_sqfile_Write     (FILE *fp, ESL_SQ *s, int format, int update);
extern int   esl_sqfile_Echo      (ESL_SQFILE *sqfp, const ESL_SQ *sq, FILE *ofp);
extern int   esl_sqfile_WriteFasta(FILE *fp, ESL_SQ *sq, int save_offsets);

extern const char *esl_sqfile_GetErrorBuf(const ESL_SQFILE *sqfp);
extern int   esl_sqfile_IsRewindable(const ESL_SQFILE *sqfp);
extern int   esl_sqfile_IsAlignment(int fmt);
extern int   esl_sqfile_EncodeFormat(char *fmtstring);
extern char *esl_sqfile_DecodeFormat(int fmt);
extern int   esl_sqfile_Position(ESL_SQFILE *sqfp, off_t offset);

extern int   esl_sqfile_Ignore  (ESL_SQFILE *sqfp, const char *ignored);
extern int   esl_sqfile_Accept  (ESL_SQFILE *sqfp, const char *accepted);
extern int   esl_sqfile_AcceptAs(ESL_SQFILE *sqfp, const char *accepted, char readas);

extern int   esl_sqfile_OpenSSI         (ESL_SQFILE *sqfp, const char *ssifile_hint);
extern int   esl_sqfile_PositionByKey   (ESL_SQFILE *sqfp, const char *key);
extern int   esl_sqfile_PositionByNumber(ESL_SQFILE *sqfp, int which);
extern int   esl_sqfile_Fetch      (ESL_SQFILE *sqfp, const char *key, ESL_SQ *sq);
extern int   esl_sqfile_FetchInfo  (ESL_SQFILE *sqfp, const char *key, ESL_SQ *sq);
extern int   esl_sqfile_FetchSubseq(ESL_SQFILE *sqfp, const char *source, int64_t start, int64_t end, ESL_SQ *sq);

extern int   esl_sqfile_Cache(const ESL_ALPHABET *abc, const char *seqfile, int fmt, const char *env, ESL_SQCACHE **ret_sqcache);
extern void  esl_sqfile_Free(ESL_SQCACHE *sqcache);

#endif /*eslSQFILE_INCLUDED*/

