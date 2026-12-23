/* Opaque, ownership-safe adapter for FLINT K[t] arithmetic. K is supplied at
   runtime by its irreducible rational minimal polynomial, never by a case. */
#include <stdlib.h>
#include <string.h>
#include <flint/fmpq_poly.h>
#include <flint/gr.h>
#include <flint/gr_poly.h>
#include <flint/nf.h>
#include <flint/nf_elem.h>
#include <flint/fmpq_poly.h>
typedef struct {nf_t nf;gr_ctx_t ctx;} Field;
typedef struct {Field *f;gr_poly_t n,d;} Fraction;
static int parse(fmpq_poly_t p,const char *text){
 char *s=strdup(text),*save=NULL,*v=strtok_r(s,",",&save);slong i=0;int status=0;fmpq_t q;fmpq_init(q);
 while(v){if(fmpq_set_str(q,v,10)){status=1;break;}fmpq_canonicalise(q);fmpq_poly_set_coeff_fmpq(p,i++,q);v=strtok_r(NULL,",",&save);}
 fmpq_clear(q);free(s);return status;
}
void *op_field(const char *mod){Field*f=malloc(sizeof(Field));fmpq_poly_t p;fmpq_poly_init(p);
 if(parse(p,mod)){fmpq_poly_clear(p);free(f);return NULL;}nf_init(f->nf,p);gr_ctx_init_nf(f->ctx,p);fmpq_poly_clear(p);return f;}
void op_field_free(Field*f){gr_ctx_clear(f->ctx);nf_clear(f->nf);free(f);}
void *op_new(Field*f){Fraction*q=malloc(sizeof(Fraction));q->f=f;gr_poly_init(q->n,f->ctx);gr_poly_init(q->d,f->ctx);int s=gr_poly_one(q->d,f->ctx);if(s)abort();return q;}
void op_free(Fraction*q){if(!q)return;gr_poly_clear(q->n,q->f->ctx);gr_poly_clear(q->d,q->f->ctx);free(q);}
long op_degree(Fraction*q,int den){return (den?q->d:q->n)->length-1;}
int op_set(Fraction*q,int den,long i,const char *text){fmpq_poly_t p;nf_elem_t x;fmpq_poly_init(p);nf_elem_init(x,q->f->nf);int s=parse(p,text);
 if(!s){nf_elem_set_fmpq_poly(x,p,q->f->nf);s=gr_poly_set_coeff_scalar(den?q->d:q->n,i,x,q->f->ctx);}nf_elem_clear(x,q->f->nf);fmpq_poly_clear(p);return s;}
void *op_coefficient(Fraction*q,int den,long i){nf_elem_t x;fmpq_poly_t p;fmpq_t c;nf_elem_init(x,q->f->nf);fmpq_poly_init(p);fmpq_init(c);
 int status=gr_poly_get_coeff_scalar(x,den?q->d:q->n,i,q->f->ctx);char *out=NULL;size_t len=0;
 if(!status){nf_elem_get_fmpq_poly(p,x,q->f->nf);for(slong j=0;j<p->length;j++){fmpq_poly_get_coeff_fmpq(c,p,j);char*s=fmpq_get_str(NULL,10,c);size_t n=strlen(s);out=realloc(out,len+n+2);if(j)out[len++]=',';memcpy(out+len,s,n);len+=n;out[len]=0;flint_free(s);}if(!out)out=strdup("0");}
 nf_elem_clear(x,q->f->nf);fmpq_poly_clear(p);fmpq_clear(c);return out;}
void op_string_free(void*p){free(p);}
static int normalize(Fraction*q){gr_ctx_struct*c=q->f->ctx;if(q->d->length==0)return 1;if(q->n->length==0)return gr_poly_one(q->d,c);
 gr_poly_t g,a,b;gr_poly_init(g,c);gr_poly_init(a,c);gr_poly_init(b,c);int s=gr_poly_gcd(g,q->n,q->d,c);
 if(!s)s=gr_poly_divexact(a,q->n,g,c);if(!s)s=gr_poly_divexact(b,q->d,g,c);
 nf_elem_t lead;nf_elem_init(lead,q->f->nf);if(!s)s=gr_poly_get_coeff_scalar(lead,b,b->length-1,c);
 if(!s)s=gr_poly_div_scalar(q->n,a,lead,c);if(!s)s=gr_poly_div_scalar(q->d,b,lead,c);
 nf_elem_clear(lead,q->f->nf);gr_poly_clear(g,c);gr_poly_clear(a,c);gr_poly_clear(b,c);return s;}
int op_normalize(Fraction*q){return normalize(q);}
/* All public Fraction operands are reduced. Cross-cancel before products,
   and for a sum cancel only against the shared denominator gcd. This keeps
   coefficient growth local without changing the field or root semantics. */
static int monic_denominator(Fraction*q){
 gr_ctx_struct*c=q->f->ctx;if(!q->d->length)return 1;
 if(!q->n->length)return gr_poly_one(q->d,c);
 nf_elem_t lead;nf_elem_init(lead,q->f->nf);
 int s=gr_poly_get_coeff_scalar(lead,q->d,q->d->length-1,c);
 if(!s)s=gr_poly_div_scalar(q->n,q->n,lead,c);
 if(!s)s=gr_poly_div_scalar(q->d,q->d,lead,c);
 nf_elem_clear(lead,q->f->nf);return s;
}
void *op_binary(Fraction*a,Fraction*b,int kind){
 if(a->f!=b->f)return NULL;
 Fraction*q=op_new(a->f);gr_ctx_struct*c=a->f->ctx;
 gr_poly_t g,h,u,v,r,w;gr_poly_init(g,c);gr_poly_init(h,c);
 gr_poly_init(u,c);gr_poly_init(v,c);gr_poly_init(r,c);gr_poly_init(w,c);
 int s=0;
 if(kind==0||kind==1){
  s=gr_poly_gcd(g,a->d,b->d,c);
  if(!s)s=gr_poly_divexact(u,a->d,g,c);
  if(!s)s=gr_poly_divexact(v,b->d,g,c);
  if(!s)s=gr_poly_mul(r,a->n,v,c);
  if(!s)s=gr_poly_mul(w,b->n,u,c);
  if(!s)s=kind==0?gr_poly_add(r,r,w,c):gr_poly_sub(r,r,w,c);
  if(!s)s=gr_poly_gcd(h,r,g,c);
  if(!s)s=gr_poly_divexact(q->n,r,h,c);
  if(!s)s=gr_poly_divexact(v,b->d,h,c);
  if(!s)s=gr_poly_mul(q->d,u,v,c);
 }else{
  gr_poly_struct *bn=kind==2?b->n:b->d,*bd=kind==2?b->d:b->n;
  if(!bd->length)s=1;
  if(!s)s=gr_poly_gcd(g,a->n,bd,c);
  if(!s)s=gr_poly_gcd(h,bn,a->d,c);
  if(!s)s=gr_poly_divexact(u,a->n,g,c);
  if(!s)s=gr_poly_divexact(v,bn,h,c);
  if(!s)s=gr_poly_mul(q->n,u,v,c);
  if(!s)s=gr_poly_divexact(r,a->d,h,c);
  if(!s)s=gr_poly_divexact(w,bd,g,c);
  if(!s)s=gr_poly_mul(q->d,r,w,c);
 }
 if(!s)s=monic_denominator(q);
 gr_poly_clear(g,c);gr_poly_clear(h,c);gr_poly_clear(u,c);
 gr_poly_clear(v,c);gr_poly_clear(r,c);gr_poly_clear(w,c);
 if(s){op_free(q);return NULL;}return q;
}
void *op_neg(Fraction*a){Fraction*q=op_new(a->f);int s=gr_poly_neg(q->n,a->n,a->f->ctx);s|=gr_poly_set(q->d,a->d,a->f->ctx);if(s){op_free(q);return NULL;}return q;}
int op_equal(Fraction*a,Fraction*b){return gr_poly_equal(a->n,b->n,a->f->ctx)==T_TRUE&&gr_poly_equal(a->d,b->d,a->f->ctx)==T_TRUE;}
