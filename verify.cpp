// Small-radius Borsuk partitions in dimension four. See paper.tex, Sections 2-6.
// Build with g++ -std=c++17 -O3 -ffp-contract=off verify.cpp -o verify
// All inequalities used for exclusion have dyadic coefficients.
// Untrusted floating-point simplex proposes cuts and nonnegative multipliers.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <utility>
#include <vector>
using namespace std;
using Z=long long;
using W=__int128_t;
constexpr int bits=44;
constexpr Z S=Z(1)<<bits;
constexpr int MS=20,MR=440;
constexpr int radius=309360,threshold=309361;
static_assert(sizeof(Z)==8 && sizeof(W)==16);
void check(bool v){ if(!v){cerr<<"failed check\n";abort();} }
// Floor division, including negative numerators. All denominators positive.
inline W divdn(W a,W b){return a>=0?a/b:-((-a+b-1)/b);}
inline W down(W a){return divdn(a,S);}
inline W up(W a){return -down(-a);}
inline Z small(W x){ check(x>=-2048*S && x<=2048*S); return Z(x); }
inline double valof(Z x){return double(x)/S;}
inline Z grid(double x){
 check(isfinite(x) && abs(x)<=256);
 Z k=Z(x*S);check(valof(k)==x);return k;
}
struct I{
 Z lo,hi;
 I():lo(0),hi(0){}
 I(int k):lo(small(W(k)*S)),hi(lo){}
 I(W l,W h):lo(small(l)),hi(small(h)){check(lo<=hi);}
 static I pt(double a){Z k=grid(a);return {k,k};}
 double mid()const{return .5*(valof(lo)+valof(hi));}
 I operator-()const{return {-hi,-lo};}
 I& operator+=(I x){return *this=I(lo+x.lo,hi+x.hi);}
 I& operator-=(I x){return *this+=-x;}
 friend I operator+(I x,I y){return x+=y;}
 friend I operator-(I x,I y){return x-=y;}
 friend I operator*(I x,I y){
  W a=W(x.lo)*y.lo,b=W(x.lo)*y.hi,c=W(x.hi)*y.lo,d=W(x.hi)*y.hi;
  return {down(min(min(a,b),min(c,d))),up(max(max(a,b),max(c,d)))};
 }
 friend I operator/(I x,int d){
  check(d>0);return {divdn(x.lo,d),-divdn(-x.hi,d)};
 }
 friend I operator/(I x,I y){
  check(y.lo>0);
  return {divdn(W(x.lo)*S,x.lo<0?y.lo:y.hi),-divdn(-W(x.hi)*S,x.hi<0?y.hi:y.lo)};
 }
};
I frac(int x,int y){return {divdn(W(x)*S,y),-divdn(-W(x)*S,y)};}
I root(I x){
 check(x.lo>=0);
 auto rt=[](Z a){
  W b=W(a)*S;
  double hint=sqrt(valof(a))*S;check(hint>=0 && hint<128*S);
  Z r=Z(hint);
  check(W(r)*r<=b+W(1000)*S && W(r)*r>=b-W(1000)*S);
  while(W(r)*r>b)--r;
  while(W(r+1)*(r+1)<=b)++r;
  check(W(r)*r<=b && W(r+1)*(r+1)>b);
  return r;
 };
 return {rt(x.lo),rt(x.hi)+1};
}
// Alternating Taylor sums, enclosing the sum between orders 12 and 14
// for cos, 13 and 15 for sin.
I trig(I x,int s){
 check(x.lo>=0 && x.hi<=S/4);
 I a=s?x:I(1), t=a;
 for(int j=2+s;j<=14+s;j+=2){
  t=-t*x*x/(j*(j-1));
  if(j>=14)return {a.lo+t.lo,a.hi};
  a+=t;
 }
 abort();
}
const I rt5=root(5),half=frac(1,2);
struct Range{double a,b;double mid()const{return (a+b)*.5;} double width()const{return b-a;}};
Range hull(I a,I b){return {valof(a.lo),valof(b.hi)};}
using Box=array<Range,MS>;
struct Line{array<double,MS+1> a{}; double k=0;};
struct Affine{
 array<I,MS> a{};
 I k;
 // Since |x_j|<=1, replacing a_j by lo(a_j) loses at most hi-lo.
 Line relax(int n)const{
  Line l; W c=k.lo;
  for(int j=0;j<n;j++){l.a[j]=valof(a[j].lo);c-=a[j].hi-a[j].lo;}
  check(c>=-256*S&&c<=256*S);
  l.k=valof(Z(c));return l;
 }
};
struct T{int i,j;I c;};
struct Quad{
 Affine p;
 vector<T> terms;
 void add(int i,int j,I c){terms.push_back({i,j,c});}
 void add(int i,I v){p.a[i]+=v;}
};
// Accumulate a positive combination at scale S^2. The LP plays no role in validity.
// Each row has coefficients bounded by 256, at most MR multipliers <= 65536.
// Thus each accumulator is below 2^(88+8+16+9+1) in absolute value.
struct Dual {
 W c=0; array<W,MS> a{};
 void add(const Line& l,double m,int n){
  if(!(m>0 && m<=65536))return;
  Z d=Z(m*S);
  c+=W(d)*grid(l.k);
  for(int j=0;j<n;j++)if(l.a[j])a[j]+=W(d)*grid(l.a[j]);
 }
 // A lower bound on L - sign*x_k, returned at scale S^2.
 W lower(const Box& b,int n,int k=-1,int sign=0)const{
  W ans=c;
  for(int j=0;j<n;j++){
   W f=down(a[j])-(j==k?sign*S:0);
   ans+=f*grid(f>0?b[j].a:b[j].b)-S;
  }
  return ans;
 }
};
struct LP{
 // Dictionary: each basic variable is RHS minus row times nonbasic variables.
 double D[MR+2][MS+3],x[MS+3],cost[MR+2];
 int basic[MR+2],non[MS+3],n,m;
 int piv(int r,int s){
  double z=1.0/D[r][s];
  D[r][s]=1;
  for(int j=0;j<=n;j++)D[r][j]*=z;
  for(int i=0;i<=m;i++)if(i!=r){
   double vv=D[i][s];D[i][s]=0;
   if(fabs(vv)>1e-15)for(int j=0;j<=n;j++)D[i][j]-=D[r][j]*vv;
  }
  swap(basic[r],non[s]);
  return 0;
 }
 bool solve(int n0,vector<Line> &lines,const Box &b){
  n=n0+1;m=n0+lines.size();check(m<MR);
  double h=0;
  for(int i=0;i<(int)lines.size();i++){
   auto &l=lines[i];double q=l.k;
   for(int j=0;j<n0;j++){
    q+=b[j].a*l.a[j];D[i][j]=l.a[j]*b[j].width();
   }
   D[i][n]=-q;D[i][n0]=1;h=max(h,q);
  }
  h+=0.00001;
  for(int i=0;i<(int)lines.size();i++)D[i][n]+=h;
  for(int j=0;j<n0;j++){
   auto &d=D[j+lines.size()];fill_n(d,n+1,0.);d[j]=1;d[n]=1;
  }
  fill_n(D[m],n+1,0.);D[m][n0]=-1;D[m][n]=-h;
  for(int i=0;i<m;i++)basic[i]=i+n;
  iota(non,non+n,0);
  for(int it=0;it<500;it++){
   int s=-1;double lo=-1e-10;
   for(int j=0;j<n;j++)if(D[m][j]<lo){lo=D[m][j];s=j;}
   if(s<0)break;
   int r=-1;double best=1e50;
   for(int i=0;i<m;i++)if(D[i][s]>1e-10){
    double t=D[i][n]/D[i][s];
    if(t<best){best=t;r=i;}
   }
   if(r<0)break;
   piv(r,s);
  }
  fill_n(cost,m,0.);fill_n(x,n,0.);
  for(int i=0;i<m;i++)if(basic[i]<n)x[basic[i]]=D[i][n];
  for(int j=0;j<n;j++)if(non[j]>=n)cost[non[j]-n]=max(0.,D[m][j]);
  for(int i=0;i<n0;i++)x[i]=b[i].a+clamp(x[i],0.,1.)*b[i].width();
  return D[m][n]<-1e-9;
 }

 bool tighten(vector<Line>&cuts,Box &b,double &ratio){
  if(D[m][n]<-1e-9 || m+2>=MR)return false;
  basic[m]=m+n;m++;
  auto initial=b;
  for(int g=0;g<n-1;g++){
   int k=g;
   double width=initial[k].width();
   if(width<1e-7)continue;
   for(int sign:{1,-1}){
    int j=0;for(;j<n;j++)if(non[j]==k)break;
    if(j<n){fill_n(D[m],n+1,0.);D[m][j]=-sign;}
    else {
     int i=0;for(;i<m;i++)if(basic[i]==k)break;check(i<m);
     for(int l=0;l<=n;l++)D[m][l]=D[i][l]*sign;
    }
  for(int it=0;it<120;it++){
   int s=-1;double lo=-1e-10;
   for(int j=0;j<n;j++)if(D[m][j]<lo){lo=D[m][j];s=j;}
   if(s<0)break;
   int r=-1;double best=1e50;
   for(int i=0;i<m;i++)if(D[i][s]>1e-10){
    double t=D[i][n]/D[i][s];
    if(t<best){best=t;r=i;}
   }
   if(r<0)break;
   piv(r,s);
  }

    Dual r;
    for(int j=0;j<n;j++){
     int k0=non[j]-n;if(k0<0||k0>=int(cuts.size()))continue;
     r.add(cuts[k0],D[m][j]*width,n-1);
    }
    W ub=-down(r.lower(b,n-1,k,sign));
    if(ub < -S)return true;
    if(ub < S){
      if(sign==1)b[k].b=min(b[k].b,valof(Z(ub)));
      else b[k].a=max(b[k].a,-valof(Z(ub)));
    }
    if(b[k].b<b[k].a)return true;
   }
   ratio+=max(0.,1-b[k].width()/width);
  }
  return false;
 }
};
struct Program {
 int n=0;
 I M;
 vector<Quad> cs;
 Quad &next(I val=0){cs.emplace_back();cs.back().p.k=val;return cs.back();}
 void cross(int i,int j,I h,int sig){
  i*=5;j*=5;
  auto &q=next(-sig*(sig>0?frac(500000,radius)-1:M));
  I co=trig(h,0),si=trig(h,1);
  I k=sig*(2*co+rt5*si)/3,l=sig*(rt5*co-2*si)/3;
  q.add(i,j,k);q.add(i+1,j+1,-k);q.add(i,j+1,-l);q.add(i+1,j,-l);
  q.add(i+2,j+3,sig);q.add(i+3,j+2,sig);
  q.add(i+4,-half*sig);q.add(j+4,-half*sig);
 }
 Box init(int h,int lo,int hi,vector<int> ts){
  check(radius==309360 && threshold==309361);
  M=frac(500000,threshold)-1;
  vector<I> phases{I(0)};
  int prev=0;
  for(int t:ts){check(t>prev && t<10000);prev=t;phases.push_back(frac(t,10000)*frac(h,1000000));}
  phases.push_back(frac(h,1000000));
  n=10*(phases.size()-1);check(n<=MS);cs.clear();
  Box b{};
  for(int i=0;i<n;i+=5){
   b[i]=hull(frac(918,1000),1);b[i+1]=hull(0,frac(95,1000));
   b[i+2]=hull(frac(-396,1000),frac(396,1000));b[i+3]=hull(frac(-16,100),frac(16,100));b[i+4]=hull(0,frac(11,100));
   for(int sg:{1,-1}){
    auto &q=next(-sg);
    for(int j=0;j<4;j++)q.add(i+j,i+j,sg);
    q.add(i+4,sg);
    auto &c=next();c.add(i+3,sg);c.add(i+1,-root(3));
   }
   auto &c=next(3*M/2);c.add(i,-1);c.add(i+1,rt5/2);c.add(i+4,frac(3,4));c.add(i+3,i+3,frac(-126,100));
   auto &v=next(M*M);v.add(i+4,M);v.add(i+4,i+4,frac(1,4));v.add(i,i,frac(-4,9));
   v.add(i,i+1,4*rt5/9);v.add(i+1,i+1,frac(-5,9));v.add(i+3,i+3,-1);
   auto &a=next(3*M/2);a.add(i,-1);a.add(i+1,frac(3,4));a.add(i+4,frac(3,4));
  }
  b[2]=hull(frac(lo,1000),frac(hi,1000));
  for(int s:{1,-1}){auto &q=next();q.add(2,-1);q.add(7,s);}
  int l=phases.size();
  for(int i=0;i<l-1;i++)for(int j=i+1;j<l;j++)cross(i==0?0:2*i,j==l-1?1:2*j+1,phases[j]-phases[i],1);
  for(int i=1;i<l-1;i++)cross(2*i,2*i+1,0,-1);
  return b;
 }
};
struct Work: Program {
 LP lp;
 long long count=0,cap=250000,certs=0;
 int maxdep=0;
 vector<Line> cuts;
 vector<int> ids;
 // A tangent to a positive square, or a McCormick plane based on two box faces.
 void plane(Affine &r,const Box &b,double*x,int i,int j,I c){
   check(c.lo>0 || c.hi<0);
   if(i==j && c.lo>0){I v=I::pt(x[i]);r.a[i]+=2*c*v;r.k-=c*v*v;return;}
   double a=b[i].a,A=b[i].b,d=b[j].a,D=b[j].b;
   if(c.hi<0)swap(d,D);
   if((A-a)*(x[j]-d)+(D-d)*(x[i]-a) > (A-a)*(D-d) ? c.lo>0 : c.hi<0){swap(a,A);swap(d,D);}
   I u=I::pt(a),v=I::pt(d);
   r.k-=c*u*v;r.a[i]+=c*v;r.a[j]+=c*u;
 }
 Line make(Quad &q,const Box &b,double *x){
  Affine r=q.p;
  for(auto [i,j,c]:q.terms)plane(r,b,x,i,j,c);
  return r.relax(n);
 }
 // On each u*v' term, add half t times the norm identity of the u endpoint.
 // Tangent to (t*u+c*v')^2/(2t), chord for -(v')^2/(2t), tangents to
 // the three remaining positive squares. The parameter t can be any positive dyadic.
 Line young(Quad &q,const Box &b,double*x,double factor){
  Affine r=q.p;
  for(auto [i,j,c]:q.terms){
   if(i%5<2){plane(r,b,x,i,j,c);continue;}
   if(i%5==3)swap(i,j);
   check(i%5==2 && j%5==3 && c.lo==c.hi && abs(c.lo)==S);
   double tmp=clamp(factor*b[j].width()/(b[i].width()+1e-10),.075,1.);
   check(tmp>=.07 && tmp<=1);
   I t=I::pt(valof(Z(tmp*S))),a=I::pt(x[i]),d=I::pt(x[j]),z=half/t;
   r.k-=t/2;r.a[i+2]+=t/2;
   r.k-=t*a*a/2+c*a*d+z*d*d;
   r.a[i]+=t*a+c*d;r.a[j]+=2*z*d+c*a;
   for(int l:{i-2,i-1,i+1}){
    I y=I::pt(x[l]);r.a[l]+=t*y;r.k-=t*y*y/2;
   }
   I e=I::pt(b[j].a),f=I::pt(b[j].b);
   r.k+=z*e*f;r.a[j]-=z*(e+f);
  }
  return r.relax(n);
 }
 double val(const Line &l,double *x){
  double z=l.k;for(int j=0;j<n;j++)z+=l.a[j]*x[j];
  return z;
 }
 bool prune(const Box &b){
  Dual r;
  for(int i=0;i<int(cuts.size());i++)if(lp.cost[i]>1e-12)r.add(cuts[i],lp.cost[i],n);
  return r.lower(b,n)>0;
 }
 void quantize(){
  for(int j=0;j<n;j++){
   check(abs(lp.x[j])<1.001);
   lp.x[j]=valof(Z(lp.x[j]*S));
  }
 }
 int node0(Box &b){
  // -1 excluded, nonnegative is the next coordinate to branch on.
  cuts.clear();ids.clear();
  for(int j=0;j<n;j++)lp.x[j]=b[j].mid();
  quantize();
  for(int s=0;s<(int)cs.size();s++){
   auto l=make(cs[s],b,lp.x);
   cuts.push_back(l);ids.push_back(s);
  }
  for(int i=0;i<n;i+=5){
    I r=I::pt(b[i+3].a),s=I::pt(b[i+3].b);
    I d=root(M*M-r*r),e=root(M*M-s*s),u=-(r+s)/(d+e);
    Affine l;l.k=3*(d-r*u)/2;l.a[i]=-1;l.a[i+1]=rt5/2;l.a[i+3]=3*u/2;l.a[i+4]=frac(3,4);
    cuts.push_back(l.relax(n));ids.push_back(-1);
    for(int v:{-26,26}){
     I vs=frac(v,100);
     Affine m;m.k=-1;m.a[i]=root(1-vs*vs);m.a[i+2]=vs;m.a[i+4]=half;
     cuts.push_back(m.relax(n));ids.push_back(-1);
    }
  }
  for(int it=0;it<6;it++){
   bool ok=lp.solve(n,cuts,b);quantize();
   if(ok && prune(b))return -1;
   int old=cuts.size();
   if(it==5)break;
   for(int s=0;s<(int)cs.size();s++){
    if(cs[s].terms.empty())continue;
    if(cs[s].terms.size()==6)for(double fac:{1.,2.}){
      auto yh=young(cs[s],b,lp.x,fac);
      if(val(yh,lp.x)+lp.D[lp.m][lp.n]>1e-7 && int(cuts.size())+n<MR-2){cuts.push_back(yh);ids.push_back(s);}
    }
    auto l=make(cs[s],b,lp.x);double w=val(l,lp.x);
    if(w+lp.D[lp.m][lp.n]>1e-7 && int(cuts.size())+n<MR-2){
      cuts.push_back(l);ids.push_back(s);
    }
   }
   if(int(cuts.size())==old)break;
  }
  double gains[MS]={};
  for(int s=0;s<int(cuts.size());s++){
   if(ids[s]<0)continue;
   double gap=val(cs[ids[s]].p.relax(n),lp.x)-val(cuts[s],lp.x);
   auto &q=cs[ids[s]];
   for(auto [i,j,c]:q.terms)gap+=c.mid()*lp.x[i]*lp.x[j];
   if(gap<1e-11)continue;
   double w=lp.cost[s]+1e-5;
   for(auto [i,j,c]:q.terms){
    double a=lp.x[i]-b[i].a,A=b[i].b-lp.x[i],d=lp.x[j]-b[j].a,D=b[j].b-lp.x[j];
    double v=abs(c.mid())*(i==j ? (c.lo>0 ? .05*b[i].width()*b[i].width():a*A) : (c.hi<0?min(a*D,A*d):min(a*d,A*D)));
    gains[i]+=w*v;gains[j]+=w*v;
   }
  }
  int k=0;
  for(int i=0;i<n;i++){
   gains[i]+=1e-7*b[i].width()*b[i].width();
   if(i%5==3)gains[i]*=3;
   if(i<10)gains[i]*=1.3;
   if(gains[i]>gains[k])k=i;
  }
  return k;
 }
 int node(Box &b){
  for(int i=0;i<6;i++){
   int j=node0(b);if(j<0)return -1;
   if(i==5)return j;
   double ratio=0;
   if(lp.tighten(cuts,b,ratio))return -1;
   if(ratio<n*.07 && b[j].width()>1.e-6)return j;
  }
  abort();
 }
 bool dfs(Box b,int dep=0){
  count++;maxdep=max(maxdep,dep);
  if(count>cap||dep>128)return false;
  int j=node(b);if(j<0){certs++;return true;}
  Box l=b,r=b;
  l[j].b=r[j].a=valof(Z(b[j].mid()*S));
  if(j%5>=2&&j%5<=3&&b[j].a<-b[j].width()/6&&b[j].b>b[j].width()/6)l[j].b=r[j].a=0;
  check(l[j].b==r[j].a && b[j].a<=l[j].b && l[j].b<=b[j].b);
  bool right=lp.x[j]>b[j].mid();
  if(right)swap(l,r);
  return dfs(l,dep+1)&&dfs(r,dep+1);
 }
};
struct Band {int lo,hi;vector<int> ts;};
const vector<Band> tests={
 {0,396,{}},
 {0,228,{9450}},{228,238,{9500}},{238,243,{9480}},{243,248,{9420}},{248,253,{9370}},{253,258,{9280}},
 {258,268,{9198}},{268,275,{8972}},{275,290,{8632}},
 {290,300,{8392}},{300,310,{8232}},{310,320,{8072}},
 {320,330,{7912}},{330,340,{7752}},{340,350,{7592}},
 {350,370,{7432}},{370,396,{7112}}
};
int main(int argc,char**argv){
 int start=0,stop=int(tests.size()),prev=0;
 if(argc==2){start=atoi(argv[1]);check(0<=start && start<stop);stop=start+1;}
 else check(argc==1);
 for(int i=0;i<int(tests.size());i++){
  auto &[lo,hi,t]=tests[i];
  if(i==0){check(lo==0 && hi==396 && t.empty());}
  else {check(lo==prev && hi>lo && !t.empty());prev=hi;}
 }
 check(prev==396);
 for(int i=start;i<stop;i++){
  auto &[lo,hi,t]=tests[i];
  Work w;
  auto b=w.init(i==0?175000:139626,lo,hi,t);
  bool ok=w.dfs(b);
  cout<<"test "<<i<<" ["<<lo<<","<<hi<<"] "<<(ok?"PASS":"UNRESOLVED")<<" nodes "<<w.count<<" leaves "<<w.certs<<" depth "<<w.maxdep<<endl;
  if(!ok)return 1;
  check(w.count==2*w.certs-1);
 }
 if(argc==1)cout<<"ALL PASS r="<<radius<<"/1000000 threshold="<<threshold<<"/1000000\n";
}
