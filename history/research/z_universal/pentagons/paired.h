/* Buckygen 1.1 plugin. Only use with -I (isolated valence-five vertices).
   Each original vertex touches a pentagon. All uncovered degree-six vertices
   must be centers of the intrinsic hexagons and hence pairwise nonadjacent. */
#define FILTER paired_filter
#define SUMMARY paired_summary
static unsigned long long counts[MAXN+1][4], orders[MAXN+1][MAXN+1];
static int paired_filter(int nt,int no,int flip){
    int n5=0, m=0, u[MAXN], p[MAXN]={0};
    ++counts[nv][0];
    for(int i=0;i<nv;++i) if(degree[i]==5){
        ++n5;
        EDGE *d=firstedge[i];
        do{
            if(degree[d->end]!=6) abort();
            ++p[d->end];
            d=d->next;
        }while(d!=firstedge[i]);
    }
    if(n5!=12) abort();
    for(int i=0;i<nv;++i)if(degree[i]==6 && !p[i])u[m++]=i;
    int v=nv-12-m;
    if(!m || v<40 || v>60 || 2*m>v-20) return 0;
    ++counts[nv][1];
    for(int i=0;i<m;++i){
        EDGE *d=firstedge[u[i]];
        do{
            if(!p[d->end])return 0;
            d=d->next;
        }while(d!=firstedge[u[i]]);
    }
    ++counts[nv][2]; ++orders[v][m];
    return 1;
}
static void paired_summary(void){
    for(int i=0;i<=MAXN;++i)if(counts[i][0])
        fprintf(stderr,"order %d %llu %llu %llu\n",i,counts[i][0],counts[i][1],counts[i][2]);
    for(int v=40;v<=60;++v)for(int m=1;m<=20;++m)if(orders[v][m])
        fprintf(stderr,"survive %d %d %llu\n",v,m,orders[v][m]);
}
