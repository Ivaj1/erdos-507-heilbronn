// Independent replay. Subdivide a single coordinate at a time.
// All arithmetic is integral. Each triangle is a quadratic in six variables.
// The quadratic part is kept as a list of monomials, including duplicates.
#include <array>
#include <algorithm>
#include <vector>
#include <iostream>
#include <cstdint>
#include <cstdlib>
using I=std::int64_t;
using Vec=std::array<I,7>;
using namespace std;
constexpr I scale=I(1)<<24;
constexpr I floorD=I((__int128(scale)*scale*1322694)/10000000);
constexpr Vec closeTo={372424,92836,507632,844747,882994,469385,0};
struct Product {int u,v,s;};
struct Test {
    vector<Product> terms;
    void add(int u,int v,int sign){
        if(!u||!v)return;
        terms.push_back({abs(u)-1,abs(v)-1,sign*(u<0?-1:1)*(v<0?-1:1)});
    }
    I upper(const Vec& x,const Vec& w) const {
        I value=0,remainder=0;
        Vec gradient{};
        for(auto t:terms){
            int i=t.u,j=t.v;
            value+=t.s*x[i]*x[j];
            gradient[i]+=t.s*x[j];
            gradient[j]+=t.s*x[i];
            remainder+=w[i]*w[j];
        }
        I bound=abs(value)+remainder;
        if(bound>=floorD)return bound;
        for(int i=0;i<6;++i)bound+=w[i]*abs(gradient[i]);
        return bound;
    }
};
vector<Test> tests;
void makeTests(){
    int X[16]={7},Y[16]={0};
    for(int i=0;i<16;++i){
        if(i%4){X[i]=-Y[i-1];Y[i]=X[i-1];}
        else if(i){X[i]=i/2-1;Y[i]=i/2;}
    }
    for(int i=0;i<16;++i) for(int j=i+1;j<16;++j) for(int k=j+1;k<16;++k){
        // A single representative per quarter-turn orbit is enough.
        if(i%4!=0)continue;
        Test f;
        int u[3]={i,j,k};
        for(int a=0;a<3;++a){
            int b=(a+1)%3;
            f.add(X[u[a]],Y[u[b]],1);
            f.add(Y[u[a]],X[u[b]],-1);
        }
        tests.push_back(f);
    }
}
I visited=0,local=0;
int longest=0;
void visit(const Vec& x,const Vec& w,int depth){
    if(++visited>6000000){cerr<<"node cap\n"; exit(2);}
    longest=max(longest,depth);
    I balance=0;
    for(int i=0;i<6;i+=2){
        I a=x[i]-w[i], b=x[i+1]-w[i+1];
        if(a*a+b*b>scale*scale)return;
        if(i!=4 && a>x[i+2]+w[i+2])return;
        balance+=x[i]+w[i]-b;
    }
    if(balance<0)return;
    for(const Test& f:tests)if(f.upper(x,w)<floorD)return;
    bool ok=true;
    for(int i=0;i<6;++i)
        if(abs(1000000*x[i]-scale*closeTo[i])+1000000*w[i]>200*scale)ok=false;
    if(ok){++local;return;}
    // Bisect in a different order from the simultaneous 4-by-4-by-4 recursion.
    constexpr int order[]={0,2,4,1,3,5};
    int j=order[depth%6];
    if(w[j]<2){cerr<<"unresolved box\n"; exit(1);}
    Vec y=x,r=w;
    r[j]/=2;
    y[j]-=r[j];visit(y,r,depth+1);
    y[j]+=2*r[j];visit(y,r,depth+1);
}
int main(){
    makeTests();
    Vec x,w;
    x.fill(scale/2);w.fill(scale/2);
    x[6]=scale;w[6]=0;
    visit(x,w,0);
    cout<<"complete "<<visited<<" binary nodes, depth "<<longest
        <<", local "<<local<<", test list "<<tests.size()<<"\n";
}
