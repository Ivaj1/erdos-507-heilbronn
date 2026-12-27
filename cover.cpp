#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
using namespace std;
using Z=long long;
constexpr int DEPTH=23;
constexpr Z H=1LL<<(DEPTH+1);
constexpr Z CUT=((__int128)H*H*13226940LL)/100000000; // strict lower threshold on twice-area
struct P{Z x,y;};
Z dot(P p,P q){return p.x*q.x+p.y*q.y;}
Z cr(P p,P q){return p.x*q.y-p.y*q.x;}
P operator-(P p,P q){return {p.x-q.x,p.y-q.y};}
P operator+(P p,P q){return {p.x+q.x,p.y+q.y};}
P rot(P p){return {-p.y,p.x};}
P inv(P p){return {p.y,-p.x};}
Z one(P p){return abs(p.x)+abs(p.y);}
P p[4][4];
void setp(int i,P a){
 p[i][0]=a;
 for(int k=1;k<4;++k) p[i][k]=rot(p[i][k-1]);
}
// Two of one orbit and one of the other. First argument is the doubled orbit.
bool same(int a,int b,Z w){
 P x=p[a][0];
 Z wa=a?w:0,wb=b?w:0;
 for(int j=1;j<=2;++j){
  P y=p[a][j];
  P diff=y-x;
  for(int k=0;k<(j==1?4:2);++k){
   P z=p[b][k];
   Z D=abs(cr(diff,z-x));
   if(D>=CUT)continue;
   P g=z-x;
   for(int l=0;l<j;++l)g=inv(g);
   Z e=wa*one(y-z+g)+wb*one(diff)+2*wa*wa+4*wa*wb;
   if(D+e<CUT)return false;
  }
 }
 return true;
}
bool diff(int a,int b,int c,Z w){
 P x=p[a][0];
 for(int j=0;j<4;++j){
  P y=p[b][j];P delta=y-x;
  for(int k=0;k<4;++k){
   P z=p[c][k];
   Z D=abs(cr(delta,z-x));
   if(D>=CUT) continue;
   Z e=w*(one(delta)+one(z-x)+(a?one(y-z):0))+(a?6:2)*w*w;
   if(D+e<CUT)return false;
  }
 }
 return true;
}
bool single(int a,Z w){
 P c=p[a][0], low=c-P{w,w}, up=c+P{w,w};
 if(dot(low,low)>H*H || 2*dot(up,up)<CUT) return false;
 return same(0,a,w)&&same(a,0,w);
}
bool pairOK(int a,int b,Z w){
 if(p[a][0].x>p[b][0].x+2*w)return false;
 return same(a,b,w)&&same(b,a,w)&&diff(0,a,b,w);
}
long long visits[DEPTH+1],leaves=0,counted=0;
bool local(Z w){
 constexpr Z ctr[6]={372424,92836,507632,844747,882994,469385};
 for(int i=1;i<=3;++i){
   P c=p[i][0];
   if(abs(c.x*1000000-H*ctr[2*i-2])+w*1000000>H*200 ||
      abs(c.y*1000000-H*ctr[2*i-1])+w*1000000>H*200)return false;
 }
 return true;
}
void branch(int dep,P u,P v,P t){
 visits[dep]++;
 if(++counted>3500000){cerr<<"node limit\n";exit(2);}
 if(dep==DEPTH){
  cerr<<"survivor "<<u.x<<" "<<u.y<<" "<<v.x<<" "<<v.y<<" "<<t.x<<" "<<t.y<<"\n";
  exit(1);
 }
 Z w=H>>(dep+2);
 P dirs[4]={{-w,-w},{w,-w},{-w,w},{w,w}};
 for(P du:dirs){
  P a=u+du;
  setp(1,a);
  if(!single(1,w))continue;
  for(P dv:dirs){
    P b=v+dv;
    setp(2,b);
    if(!single(2,w)||!pairOK(1,2,w))continue;
    for(P dt:dirs){
     P c=t+dt;
     if(a.x+b.x+c.x+6*w<a.y+b.y+c.y)continue;
     setp(3,c);
     if(!single(3,w)||!pairOK(1,3,w)||!pairOK(2,3,w)||!diff(1,2,3,w))continue;
     if(local(w)){++leaves;continue;}
     branch(dep+1,a,b,c);
     setp(1,a);setp(2,b);
    }
  }
 }
}
int main(){
 setp(0,{H,0});
 P mid={H/2,H/2};
 branch(0,mid,mid,mid);
 for(int j=0;j<=DEPTH;++j)cout<<j<<" "<<visits[j]<<"\n";
 cout<<"complete "<<counted<<" local "<<leaves<<"\n";
}
