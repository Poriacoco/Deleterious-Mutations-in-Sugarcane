/* Extract all Chr08 two-state events using the post-QC GT mask. */
#define _POSIX_C_SOURCE 200809L
#include <htslib/vcf.h>
#include <htslib/bgzf.h>
#include <htslib/kstring.h>
#include <stdint.h>
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define CHECK(x) do{ if(!(x)){fprintf(stderr,"check failed %s:%d %s\n",__FILE__,__LINE__,#x);exit(2);} }while(0)
enum{N=389,R=390};
static const char *label[]={"Cultivar","Officinarum","Wild"};
static const int size[]={237,49,103},off[]={0,237,286},minpc[]={0,27,57};
static const char *types[]={"SNP","Indel","MNP","Other"};
static FILE *out(const char *name){ FILE*f=fopen(name,"wb");CHECK(f);return f;}
static BGZF *gz(const char *name,int threads){
 BGZF*f=bgzf_open(name,"w3");CHECK(f); CHECK(!bgzf_mt(f,threads,32));return f;
}
static void put(BGZF*f,kstring_t*k){CHECK(kputc('\n',k)>=0);CHECK(bgzf_write(f,k->s,k->l)==(ssize_t)k->l);k->l=0;}
static void wr(FILE *f,void *p,size_t n){CHECK(fwrite(p,1,n,f)==n);}
typedef struct {int32_t n,ac;double sum,ss;} Stat;
typedef struct {int32_t pos,type,row,step;Stat g[3];} Data;
int main(int argc,char **argv){
 CHECK(argc==4 && sizeof(Data)==88);
 int limit=atoi(argv[3]);
 htsFile*f=bcf_open(argv[1],"r"); CHECK(f && hts_set_threads(f,2)==0);
 bcf_hdr_t*h=bcf_hdr_read(f); CHECK(h&&bcf_hdr_nsamples(h)==R);
 int idx[N],ns[3]={0},seen[R]={0};char id[512],g[128];
 FILE*pop=fopen(argv[2],"r");CHECK(pop&&fscanf(pop,"%511s%127s",id,g)==2&&!strcmp(id,"IID")&&!strcmp(g,"Group"));
 while(fscanf(pop,"%511s%127s",id,g)==2){
    int b=bcf_hdr_id2int(h,BCF_DT_SAMPLE,id),j=0;
    while(j<3&&strcmp(label[j],g))j++;
    CHECK(b>=0&&b<R&&j<3&&!seen[b]&&ns[j]<size[j]);
    idx[off[j]+ns[j]++]=b;seen[b]=1;
 }
 CHECK(!ferror(pop)&&!fclose(pop));
 for(int j=0;j<3;j++)CHECK(ns[j]==size[j]);
 for(int b=0;b<R;b++)if(!seen[b])CHECK(!strcmp(h->samples[b],"SRR21866402"));
 BGZF*vc=gz("events8.vcf.gz",3),*keys=gz("events.keys.tsv.gz",1);
 FILE*gr=out("groups.tsv"),*step=out("step.keys"),*bin=out("events.bin");
 FILE*pc[]={NULL,out("So.pc.bin"),out("Ss.pc.bin")},*pi[]={NULL,out("So.pc.tsv"),out("Ss.pc.tsv")};
 FILE*xp=out("xp.ad"),*xpmap=out("xp.ad.tsv");
 kstring_t k={0,0,NULL};
 CHECK(kputs("##fileformat=VCFv4.2\n##source=Chr08_binary_events_dummy_AC_for_piawka_only\n##contig=<ID=Chr08,length=62755067>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Eight-unit event dosage\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",&k)>0);
 for(int i=0;i<N;i++){
    const char *name=h->samples[idx[i]];
    CHECK(ksprintf(&k,"\t%s",name)>0);fprintf(gr,"%s\t%s\n",name,i<237?"Sh":i<286?"So":"Ss");
 }
 put(vc,&k); CHECK(!fclose(gr));
 char code[10][16];
 for(int d=0;d<=9;d++){
   for(int i=0;i<8;i++){code[d][2*i]=d==9?'.':i>=8-d?'1':'0';code[d][2*i+1]='/';}
   code[d][15]=0;
 }
 CHECK(kputs("CHROM\tPOS\tID\tREF\tALT\tType\tRow",&k)>0);put(keys,&k);
 for(int j=1;j<=2;j++)fprintf(pi[j],"Row\tPOS\tType\tN\tAC8\tVaries\n");
 fprintf(xpmap,"Row\tPOS\tType\tN_So\tN_Ss\n");
 int32_t *gt=NULL,*ad=NULL,*dp=NULL;int ng=0,na=0,nd=0;
 bcf1_t*v=bcf_init();CHECK(v);
 int rc=0,prev=0,row=0,steps=0,counts[4]={0},pcn[3]={0},xsn=0;
 long valid=0,dpdiff=0,scaled_diff=0,rounded_bad=0;
 while((!limit||row<limit)&&(rc=bcf_read(f,h,v))==0){
    row++;CHECK(v->rid>=0&&!v->errcode&&v->n_allele==2&&!strcmp(bcf_hdr_id2name(h,v->rid),"Chr08"));
    CHECK(!bcf_unpack(v,BCF_UN_STR));
    int t=bcf_get_variant_types(v);int type=t==VCF_SNP?0:t==VCF_INDEL?1:t==VCF_MNP?2:3;
    counts[type]++;
    Data dat={.pos=v->pos+1,.type=type,.row=row};
    CHECK(dat.pos>=prev&&dat.pos<=62755067);prev=dat.pos;
    CHECK(bcf_get_genotypes(h,v,&gt,&ng)==2*R);
    CHECK(bcf_get_format_int32(h,v,"AD",&ad,&na)==2*R);
    CHECK(bcf_get_format_int32(h,v,"DP",&dp,&nd)==R);
    uint8_t dose[N];double ratios[N],sum=0;int n=0;
    CHECK(ksprintf(&k,"Chr08\t%d\tE%d\tA\tC\t.\tPASS\t.\tGT",prev,row)>0);
    for(int i=0;i<N;i++){
       int b=idx[i],j=i<237?0:i<286?1:2;Stat *s=&dat.g[j];dose[i]=9;ratios[i]=-1;
       int u=gt[2*b],w=gt[2*b+1];
       if(!bcf_gt_is_missing(u)&&!bcf_gt_is_missing(w)&&u!=bcf_int32_vector_end&&w!=bcf_int32_vector_end){
          int a=ad[2*b],c=ad[2*b+1];double depth=(double)a+c;
          CHECK(bcf_gt_allele(u)<=1&&bcf_gt_allele(w)<=1&&a>=0&&c>=0&&depth>0&&dp[b]>=8);
          double x=c/depth;
          int d=(int)nearbyint(8*x);CHECK(d>=0&&d<=8);
          valid++;dpdiff+=depth!=dp[b];scaled_diff+=nearbyint(8.0*c/dp[b])!=d;
          rounded_bad+=nearbyint(8.0*a/dp[b])+nearbyint(8.0*c/dp[b])!=8;
          s->n++;s->ac+=d;s->sum+=x;s->ss+=x*x;dose[i]=d;ratios[i]=x;sum+=x;n++;
       }
       CHECK(kputc('\t',&k)>=0&&kputsn(code[dose[i]],15,&k)==15);
    }
    put(vc,&k);
    CHECK(ksprintf(&k,"Chr08\t%d\t%s\t%s\t%s",prev,v->d.id,v->d.allele[0],v->d.allele[1])>0);
    dat.step=n>=234&&sum/n>=.05-1e-12&&sum/n<=.95+1e-12;
    if(dat.step){CHECK(fprintf(step,"%s\n",k.s)>0);steps++;}
    CHECK(ksprintf(&k,"\t%s\t%d",types[type],row)>0);put(keys,&k);
    wr(bin,&dat,sizeof dat);
    for(int j=1;j<=2;j++){
       Stat*s=&dat.g[j];if(s->n<minpc[j]||20*s->ac<8*s->n||20*s->ac>19*8*s->n)continue;
       int lo=9,hi=-1;
       for(int i=off[j];i<off[j]+size[j];i++)if(dose[i]!=9){
           if(dose[i]<lo)lo=dose[i];
           if(dose[i]>hi)hi=dose[i];
       }
       fprintf(pi[j],"%d\t%d\t%s\t%d\t%d\t%d\n",row,prev,types[type],s->n,s->ac,hi>lo);
       wr(pc[j],dose+off[j],size[j]);pcn[j]++;
    }
    if(dat.g[1].n>=40&&dat.g[2].n>=83){
       fprintf(xpmap,"%d\t%d\t%s\t%d\t%d\n",row,prev,types[type],dat.g[1].n,dat.g[2].n);
       wr(xp,ratios+off[1],(N-off[1])*sizeof(double));xsn++;
    }
 }
 CHECK((limit&&row==limit)||(!limit&&rc==-1&&row==1859255&&steps==644355));
 CHECK(!fclose(xp)&&!fclose(xpmap)&&!fclose(bin)&&!fclose(step)&&!bgzf_close(vc)&&!bgzf_close(keys));
 for(int j=1;j<=2;j++)CHECK(!fclose(pc[j])&&!fclose(pi[j]));
 fprintf(stdout,"rows=%d types=%d,%d,%d,%d step01=%d So_pc=%d Ss_pc=%d xp_pre=%d\nvalid=%ld dp!=sumAD=%ld ALTdiff=%ld raw_rounded_total_not8=%ld\n",row,counts[0],counts[1],counts[2],counts[3],steps,pcn[1],pcn[2],xsn,valid,dpdiff,scaled_diff,rounded_bad);
 free(k.s);free(gt);free(ad);free(dp);bcf_destroy(v);bcf_hdr_destroy(h);CHECK(!bcf_close(f));return 0;
}
