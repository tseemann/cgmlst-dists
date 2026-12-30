#define _POSIX_C_SOURCE 200809L
#include <string.h>
#include <unistd.h>
#include <stdio.h>
#include <stdlib.h>
#include <getopt.h>
#include <ctype.h>
#include <stdint.h>
#include <sys/types.h>
#include <omp.h>

#define VERSION "0.8.1"
#define EXENAME "cgmlst-dists"
#define GITHUB_URL "https://github.com/tseemann/cgmlst-dists"
//#define DEBUG

const int MAX_ASM  = 1E5;
const char* DELIMS = "\n\r\t";
const int IGNORE_ALLELE = 0;
const char REPLACE_CHAR = ' ';

//------------------------------------------------------------------------
void show_help(int retcode)
{
  FILE* out = (retcode == EXIT_SUCCESS ? stdout : stderr);

  static const char str[] = {
      "SYNOPSIS\n  Pairwise CG-MLST distance matrix from allele call tables\n"
      "USAGE\n  %s [options] chewbbaca.tab > distances.tsv\n"
      "OPTIONS\n"
      "  -h\tShow this help\n"
      "  -v\tPrint version and exit\n"
      "  -q\tQuiet mode; do not print progress information\n"
      "  -j N\tUse this many CPU threads [1]\n"
      "  -c\tUse comma instead of tab in output\n"
      "  -p\tOutput PHYLIP distance matrix\n"
      "  -H\tHashed allele profiles (e.g. chewBBACA --hash-profiles)\n"
      "  -m N\tOutput: 1=lower-tri 2=upper-tri 3=full [3]\n"
      "  -x N\tStop calculating beyond this distance [999]\n"
//      "  -t N\tNumber of threads to use [1]\n"
      "URL\n  %s\n"};
  fprintf(out, str, EXENAME, GITHUB_URL);
  exit(retcode);
}

//------------------------------------------------------------------------
int distance(const int* restrict a, const int* restrict b, size_t len, int maxdiff)
{
  int diff = 0;
  size_t i = 0;
  const size_t block = 64;
  for (; i + block <= len; i += block) {
    int bdiff = 0;
    for (size_t k = 0; k < block; k++) {
      int ai = a[i + k];
      int bi = b[i + k];
      bdiff += (ai != bi) & (ai != IGNORE_ALLELE) & (bi != IGNORE_ALLELE);
    }
    diff += bdiff;
    if (diff >= maxdiff) return maxdiff;
  }
  for (; i < len; i++) {
    int ai = a[i];
    int bi = b[i];
    diff += (ai != bi) & (ai != IGNORE_ALLELE) & (bi != IGNORE_ALLELE);
  }
  return diff >= maxdiff ? maxdiff : diff;
}

//------------------------------------------------------------------------
int distance_u64(const uint64_t* restrict a, const uint64_t* restrict b, size_t len, int maxdiff)
{
  int diff = 0;
  size_t i = 0;
  const size_t block = 64;
  for (; i + block <= len; i += block) {
    int bdiff = 0;
    for (size_t k = 0; k < block; k++) {
      uint64_t ai = a[i + k];
      uint64_t bi = b[i + k];
      bdiff += (ai != bi) & (ai != IGNORE_ALLELE) & (bi != IGNORE_ALLELE);
    }
    diff += bdiff;
    if (diff >= maxdiff) return maxdiff;
  }
  for (; i < len; i++) {
    uint64_t ai = a[i];
    uint64_t bi = b[i];
    diff += (ai != bi) & (ai != IGNORE_ALLELE) & (bi != IGNORE_ALLELE);
  }
  return diff >= maxdiff ? maxdiff : diff;
}

//------------------------------------------------------------------------
// Convert a hex allele hash (e.g. CRC32/MD5/SHA1/SHA256) to a non-zero uint64_t.
// Missing/non-hex tokens (LNF, ASM, NIPH, PLOT3, NA, -, 0, etc.) return IGNORE_ALLELE.
static uint64_t parse_hash(const char* s)
{
  if (strncmp(s, "INF-", 4) == 0) {
    s += 4;
  }
  if (*s == '\0') return IGNORE_ALLELE;

  int all_zero = 1;
  uint64_t h = 14695981039346656037ULL; // FNV-1a 64-bit offset basis
  for (const unsigned char* p = (const unsigned char*)s; *p; p++) {
    if (!isxdigit(*p)) {
      return IGNORE_ALLELE;
    }
    unsigned char c = (unsigned char)tolower(*p);
    if (c != '0') all_zero = 0;
    h ^= c;
    h *= 1099511628211ULL; // FNV-1a 64-bit prime
  }
  if (all_zero) return IGNORE_ALLELE;
  return h == IGNORE_ALLELE ? 1 : h;
}

//------------------------------------------------------------------------
static inline char* append_int(char* p, int val)
{
  unsigned int u;
  if (val < 0) {
    *p++ = '-';
    u = (unsigned int)(-(val + 1)) + 1U;
  } else {
    u = (unsigned int)val;
  }
  char tmp[16];
  int n = 0;
  do {
    tmp[n++] = (char)('0' + (u % 10));
    u /= 10;
  } while (u);
  while (n--) *p++ = tmp[n];
  return p;
}

//------------------------------------------------------------------------
void* calloc_safe(size_t nmemb, size_t size) 
{
  if (size && nmemb > ((size_t)-1) / size) {
    fprintf(stderr, "ERROR: allocation size overflow (%zu x %zu bytes)\n", nmemb, size);
    exit(EXIT_FAILURE);
  }
  size_t bytes = nmemb * size;
  void* ptr = calloc(nmemb, size);
  if (ptr == NULL) {
    fprintf(stderr, "ERROR: could not allocate %zu kb RAM\n", bytes>>10);
    exit(EXIT_FAILURE);
  }
  return ptr;
}

//------------------------------------------------------------------------

int str_replace(char* str, char* old, char* new)
{
  size_t sl = strlen(str)+1;
  size_t ol = strlen(old)+1;
  size_t nl = strlen(new)+1;
  if (ol < 1 || nl < 1 || ol != nl || sl < ol) {
    fprintf(stderr, "ERROR: str_replace(%lu,%lu,%lu)\n", sl, ol, nl);
    exit(EXIT_FAILURE);
  }

  // char *strstr(const char *haystack, const char *needle);
  char* p = NULL;
  while ( (p = strstr(str, old)) != NULL ) {
    memcpy(p, new, ol-1); // why doesn't just "ol" work?
  }
  return sl;
}


//------------------------------------------------------------------------

void cleanup_line(char* str)
{
  char* s = str;
#ifdef DEBUG
  fprintf(stderr, "BEFORE: %s", str);
#endif
  // skip over first column (ID)
  while (*s != 0 && *s != '\t') s++;

  // chewBBACA codes
  // LNF NIPH INF-nnn PLOT3 PLOT5 ASM
  // these two are special as they end in numbers
  // and don't want to confuse with INF-xxx
  str_replace(s, "PLOT3", "    0");
  str_replace(s, "PLOT5", "    0");

  // replace alpha with space so atoi() works
  // NOTE: inferred/assigned alleles like
  // "INF-1" or "INF-431" become -ve integers
  // -1 and -431 respectively
  while (*s++) {
    if (isalpha(*s)) {
      *s = REPLACE_CHAR;
    }
  }
#ifdef DEBUG
  fprintf(stderr, "AFTER : %s", str);
#endif
}

//------------------------------------------------------------------------
int main(int argc, char* argv[])
{
  // parse command line parameters
  int opt, quiet = 0, csv = 0, phylip = 0, hashed = 0, threads = 1, mode = 3, maxdiff = 999;
  int cpus = 1;
  while ((opt = getopt(argc, argv, "hqcHpvm:t:x:j:")) != -1) {
    switch (opt) {
      case 'h': show_help(EXIT_SUCCESS); break;
      case 'q': quiet = 1; break;
      case 'c': csv = 1; break;
      case 'p': phylip = 1; break;
      case 'H': hashed = 1; break;
      case 't': threads = atoi(optarg); break;
      case 'm': mode = atoi(optarg); break;
      case 'x': maxdiff = atoi(optarg); break;
      case 'j': cpus = atoi(optarg); break;
      case 'v': printf("%s %s\n", EXENAME, VERSION); exit(EXIT_SUCCESS);
      default: show_help(EXIT_FAILURE);
    }
  }

  // require a filename argument
  if (optind >= argc) {
    show_help(EXIT_FAILURE);
    return 0;
  }
  const char* infile = argv[optind];

  // parameter sanity check
  if (threads < 1) threads = 1;

  // say hello
  if (!quiet) {
    fprintf(stderr, "This is %s %s\n", EXENAME, VERSION);
    // fprintf(stderr, "Using %d threads (threads>1 currently unsupported).\n", threads);
  }

  // use -j cpu cores
  omp_set_num_threads(cpus);

  // read file one line at a time
  FILE* in = (FILE*) fopen(infile, "r");
  if (! in) {
    fprintf(stderr, "ERROR: can not open file '%s'\n", infile);
    exit(EXIT_FAILURE);
  }

  // allocate RAM
  char* buf = NULL;
  size_t buf_cap = 0;

  char** id  = (char**) calloc_safe( MAX_ASM, sizeof(char*) );
  int** call = hashed ? NULL : (int**) calloc_safe( MAX_ASM, sizeof(int*) );
  uint64_t** hcall = hashed ? (uint64_t**) calloc_safe( MAX_ASM, sizeof(uint64_t*) ) : NULL;

  int row = -1;
  int ncol = 0;
  int lineno = 0;
   
  while (getline(&buf, &buf_cap, in) != -1)
  {
    lineno++;

    // skip blank or whitespace-only lines
    const char* p = buf;
    while (*p == ' ' || *p == '\t' || *p == '\r' || *p == '\n') p++;
    if (*p == '\0') continue;

    // cleanup non-numerics in NON-HEADER lines (integer mode only)
    if (!hashed && row >= 0) cleanup_line(buf);

    // scan for tab separated values
    char* save;
    char* s = strtok_r(buf, DELIMS, &save);
    int col = -1;
    while (s) {
#ifdef DEBUG
      fprintf(stderr, "DEBUG: row=%d col=%d/%d s='%s'\n", row, col, ncol, s);
#endif
      if (row >= 0) {
        if (col < 0) {
          if (row >= MAX_ASM) {
            fprintf(stderr, "\nERROR: too many rows, can only handle %d\n", MAX_ASM);
            exit(EXIT_FAILURE);
          }
          if (strlen(s)==0) {
            fprintf(stderr, "\nERROR: line %d has an empty ID in first column\n", lineno);
            exit(EXIT_FAILURE);
          }
          id[row] = strdup(s);
          if (hashed) {
            hcall[row] = (uint64_t*) calloc_safe(ncol, sizeof(uint64_t));
          } else {
            call[row] = (int*) calloc_safe(ncol, sizeof(int));
          }
        }
        else {
          if (col >= ncol) {
            fprintf(stderr, "\nERROR: line %d had too many cols, expected %d\n", lineno, ncol+1);
            exit(EXIT_FAILURE);
          }
          if (hashed) {
            hcall[row][col] = parse_hash(s);
          } else {
            // INF-xxxx are returned as -ve numbers
            call[row][col] = abs( atoi(s) );
          }
        }
      }
      else {
        // just parsing columns on first row
      }
      col++;
      s = strtok_r(NULL, DELIMS, &save);
    }
    row++;
    //if (!quiet) fprintf(stderr, "row %d has %d cols\n", row, col) ;
    if (!quiet) fprintf(stderr, "\rLoaded row %d", row);
    if (row==0) ncol = col;
    
    if (col != ncol) {
      fprintf(stderr, "\nERROR: line %d had %d cols, expected %d\n", lineno, col+1, ncol+1);
      exit(EXIT_FAILURE);
    }
  }
  int nrow = row > 0 ? row : 0;
  fclose(in);
  
  // what we collected
  if (!quiet) fprintf(stderr, "\rLoaded %d samples x %d allele calls\n", nrow, ncol);

  if (!quiet) fprintf(stderr, "Writing distance matrix to stdout...\n");

  // use a larger stdout buffer for big matrices
  setvbuf(stdout, NULL, _IOFBF, 1 << 20);

  // separator choice
 
  // Print header row
  char sep = csv ? ',' : '\t';
  if (phylip) {
    printf("    %d\n", nrow);
  } else {
    for (int j=0; j < nrow; j++) {
      if (j==0) printf(EXENAME);
      printf("%c%s", sep, id[j]);
    }
    printf("\n");
  }

  // Print matrix
  size_t total_pairs = 0;
  if ((mode & 3) == 3) {
    total_pairs = (size_t)nrow * (size_t)nrow;
  } else if (mode & 3) {
    total_pairs = phylip
      ? (nrow > 0 ? (size_t)nrow * (size_t)(nrow - 1) / 2 : 0)
      : (size_t)nrow * (size_t)(nrow + 1) / 2;
  } else {
    total_pairs = phylip ? 0 : (size_t)nrow;
  }
  size_t done_pairs = 0;

  size_t max_id_len = 10;
  for (int j=0; j < nrow; j++) {
    size_t l = strlen(id[j]);
    if (l > max_id_len) max_id_len = l;
  }

  if (nrow > 0) {
    size_t outbuf_cap = max_id_len + (size_t)nrow * 12 + 32;
    #pragma omp parallel
    {
      int* dist = (int*) calloc_safe(nrow, sizeof(int));
      char* outbuf = (char*) calloc_safe(outbuf_cap, sizeof(char));

      #pragma omp for ordered schedule(dynamic)
      for (int j=0; j < nrow; j++) {
        int start = (mode & 1) ?    0 : (phylip ? j+1 : j)  ;  // upper?
        int end   = (mode & 2) ? nrow : (phylip ? j   : j+1);  // lower?

        for (int i=start; i < end; i++) {
          dist[i] = (i == j) ? 0
            : (hashed ? distance_u64(hcall[j], hcall[i], ncol, maxdiff)
                      : distance(call[j], call[i], ncol, maxdiff));
        }

        // format entire row in parallel before entering ordered section
        char* op = outbuf;
        size_t idlen = strlen(id[j]);
        memcpy(op, id[j], idlen);
        op += idlen;
        if (phylip) {
          if (end > start) {
            while (idlen < 10) { *op++ = ' '; idlen++; }
            for (int i=start; i < end; i++) {
              *op++ = ' ';
              op = append_int(op, dist[i]);
            }
          }
        } else {
          for (int i=start; i < end; i++) {
            *op++ = sep;
            op = append_int(op, dist[i]);
          }
        }
        *op++ = '\n';
        size_t outlen = (size_t)(op - outbuf);

        #pragma omp ordered
        {
          if (end > start) done_pairs += (size_t)(end - start);
          if (!quiet && total_pairs > 0) {
            fprintf(stderr, "\rCalculating distances: %.2f%%", done_pairs * 100.0 / total_pairs);
          }
          fwrite(outbuf, 1, outlen, stdout);
        }
      }

      free(outbuf);
      free(dist);
    }
  }
  if (!quiet) fprintf(stderr, "\n");

  // free RAM
  for (int i=0; i < nrow; i++) {
    free( id[i] );
    if (hashed) free( hcall[i] );
    else        free( call[i] );
  }
  free(id);
  free(call);
  free(hcall);
  free(buf);

  if (!quiet) fprintf(stderr, "\nDone.\n");

  return 0;
}

//------------------------------------------------------------------------
