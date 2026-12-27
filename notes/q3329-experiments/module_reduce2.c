/* Hooiwagen. See repository LICENSE for the base terms.
 * PUBLIC ATTRIBUTION CONDITION: Any person or entity using this software,
 * its copies and modifications, must ensure every public product produced
 * with it -- including benchmark results, hall-of-fame entries, publications
 * and web pages -- conspicuously states "Built upon Hooiwagen" and links to
 * this repository. Public use without it is unlicensed.
 */
/* module_reduce2: module-CVP -- reduce one target vector against all
 * rotations rot^k(b_j) of basis rows. Each accepted step strictly decreases
 * the exact squared norm (gain computed with the rotation's own norm).
 * Usage: module_reduce2 BASIS POLY TARGET OUT [sweeps]
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

typedef __int128 i128;
typedef unsigned __int128 u128;
static int n;
static i128 *B, *f, *R, *R2, *v;
static const i128 LIM = (i128)1 << 40;

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static i128 parse128(const char *s) { i128 x = 0; int neg = 0, seen = 0; for (; *s; s++) { if (*s == '-' && !seen) { neg = 1; seen = 1; } else if (*s >= '0' && *s <= '9') { x = x * 10 + (*s - '0'); seen = 1; } } return neg ? -x : x; }
static void print128(FILE *o, i128 x) { char b[64]; int k=64,neg=x<0; u128 u=neg?(u128)(-x):(u128)x; if(!u)b[--k]='0'; while(u){b[--k]=(char)('0'+(int)(u%10)); u/=10;} if(neg)b[--k]='-'; fwrite(b+k,1,(size_t)(64-k),o); }
static u128 norm_of(const i128 *x) { u128 s=0; for(int i=0;i<n;i++) s+=(u128)(x[i]*x[i]); return s; }
static int small(const i128 *x) { for(int i=0;i<n;i++) if(x[i]>=LIM||x[i]<=-LIM) return 0; return 1; }
static void rotate(const i128 *src, i128 *dst) {
    i128 t = src[n-1];
    dst[0] = -t * f[0];
    for (int i=1;i<n;i++) dst[i] = src[i-1] - t * f[i];
}

int main(int argc, char **argv) {
    double t0 = now();
    if (argc < 5) { fprintf(stderr, "usage: module_reduce2 BASIS POLY TARGET OUT [sweeps]\n"); return 2; }
    FILE *fp = fopen(argv[1], "r"); if(!fp){perror("basis");return 1;}
    char *line=NULL; size_t cap=0;
    if (getline(&line,&cap,fp)<0) return 1;
    n=0; for(char *p=line;*p;){while(*p==' '||*p=='\t'||*p=='\r'||*p=='\n')p++; if(!*p)break; n++; while(*p&&*p!=' '&&*p!='\t'&&*p!='\r'&&*p!='\n')p++;}
    free(line); rewind(fp);
    B=malloc(sizeof(i128)*(size_t)n*n); f=malloc(sizeof(i128)*n); R=malloc(sizeof(i128)*n); R2=malloc(sizeof(i128)*n); v=malloc(sizeof(i128)*n);
    for(int i=0;i<n*n;i++){char tok[256]; if(fscanf(fp,"%255s",tok)!=1){fprintf(stderr,"short basis\n");return 1;} B[i]=parse128(tok);}
    fclose(fp);
    FILE *ft=fopen(argv[3],"r"); if(!ft){perror("target");return 1;}
    for(int i=0;i<n;i++){char tok[256]; if(fscanf(ft,"%255s",tok)!=1){fprintf(stderr,"short target\n");return 1;} v[i]=parse128(tok);}
    fclose(ft);
    FILE *fq=fopen(argv[2],"r"); if(!fq){perror("poly");return 1;}
    for(int i=0;i<=n;i++){char tok[256]; if(fscanf(fq,"%255s",tok)!=1){fprintf(stderr,"short poly\n");return 1;} if(i<n)f[i]=parse128(tok);}
    fclose(fq);
    int sweeps = argc>5?atoi(argv[5]):10;
    u128 qv = norm_of(v);
    fprintf(stderr,"n=%d q0=%.6Le\n",n,(long double)qv); fflush(stderr);
    long long steps=0;
    for(int sw=0;sw<sweeps;sw++){
        long long gains=0;
        for(int j=0;j<n;j++){
            i128 *b=B+(size_t)j*n;
            memcpy(R,b,sizeof(i128)*n);
            for(int k=0;k<n;k++){
                if(small(R)){
                    u128 qR=norm_of(R);
                    i128 C=0; for(int t=0;t<n;t++) C+=v[t]*R[t];
                    long long c0=llroundl((long double)C/(long double)qR);
                    if(c0>8)c0=8; if(c0<-8)c0=-8;
                    long long bc=0; i128 bg=0;
                    for(long long c=c0-1;c<=c0+1;c++){ i128 cc=c,g=cc*(2*C-cc*(i128)qR); if(g>bg){bg=g;bc=c;} }
                    if(bg>0 && bc){
                        int ok=1, nz=0;
                        for(int t=0;t<n;t++){ i128 x=v[t]-bc*R[t]; if(x) nz=1; if(x>=(i128)1<<62||x<=-((i128)1<<62)){ok=0;break;} }
                        if(ok && nz){
                            for(int t=0;t<n;t++) v[t]-=bc*R[t];
                            qv-=(u128)bg; gains++; steps++;
                        }
                    }
                }
                rotate(R,R2); i128 *tmp=R; R=R2; R2=tmp;
            }
        }
        fprintf(stderr,"sweep %d gains=%lld q=%.6Le elapsed=%.1f\n",sw,gains,(long double)qv,now()-t0); fflush(stderr);
        if(!gains) break;
    }
    FILE *out=fopen(argv[4],"w");
    fputc('[',out);
    for(int t=0;t<n;t++){ if(t) fputc(' ',out); print128(out,v[t]); }
    fputs("]\n",out);
    fclose(out);
    fprintf(stderr,"DONE steps=%lld q_final=%.6Le elapsed=%.1f\n",steps,(long double)qv,now()-t0);
    return 0;
}
