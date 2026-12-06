/* openPrimeR: replaces Primer3's thal_trace.c, which writes static variables on
   every call of thal(), also when no dump is asked for. That is a data race
   when thal() runs on several threads. Nothing is dumped here. */
#include "thal_internal.h"

void dpt_dump_close(void) {}

void dpt_dump(struct dpt_entry **dpt, int len1, int len2, int is_hairpin,
              const char *label) {
    (void)dpt;
    (void)len1;
    (void)len2;
    (void)is_hairpin;
    (void)label;
}

void send5_dump(double *send5, double *hend5, int len, const char *label) {
    (void)send5;
    (void)hend5;
    (void)len;
    (void)label;
}
