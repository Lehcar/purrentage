/* split_reads PAIRS_PER_PIECE FIRST_PIECE COMMAND: read interleaved FASTQ on stdin and feed it to "COMMAND N" in pieces.
 * Skips the pieces before FIRST_PIECE, so an interrupted alignment can resume. Stops if any piece fails or the file is cut off. */
#include <stdio.h>
#include <stdlib.h>
#include <signal.h>
int main(int c, char **v) {
  if (c != 4) return 2;
  char *L = 0, cmd[4096]; size_t C = 0; ssize_t n; long per = atol(v[1]) * 8, first = atol(v[2]), i, j, k;
  signal(SIGPIPE, SIG_IGN);
  for (i = 0; i < first * per; i++) if ((n = getline(&L, &C, stdin)) <= 0) return 0;   /* everything was already done */
  for (k = first; (n = getline(&L, &C, stdin)) > 0; k++) {
    snprintf(cmd, sizeof cmd, "%s %ld", v[3], k); FILE *p = popen(cmd, "w"); if (!p) return 3; j = 0;
    do {
      if (j % 4 == 0 && L[0] != '@') { fprintf(stderr, "This does not look like FASTQ.\n"); return 4; }
      if (fwrite(L, 1, n, p) != (size_t)n) { fprintf(stderr, "Piece %ld stopped early.\n", k); return 5; }
      j++;
    } while (j < per && (n = getline(&L, &C, stdin)) > 0);
    if (j % 8) { fprintf(stderr, "The reads end in the middle of a pair.\n"); return 6; }
    if (pclose(p)) { fprintf(stderr, "Piece %ld failed.\n", k); return 7; }
  }
  return ferror(stdin) ? 8 : 0;
}
