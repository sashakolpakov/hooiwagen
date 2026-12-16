#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <iostream>
#include <limits>
#include <vector>
using I=std::int64_t;
struct Walk {
 int n=0; I S=0,cap=0,budget=0,visits=0,leaves=0;
 I t[64][64]{},w[64]{},u[64]{},lim[64]{},v[64]{};
 static I root(I a){I s=I(std::sqrt(double(a)));while(s+1<=a/(s+1))++s;while(s&&s>a/s)--s;return s;}
 static I floor_div(I v,I p){return v/p-(v%p<0);}
 void rec(int i,I A,I B,bool active){
  if(++visits>2000000000LL)std::exit(3);
  if(i<0){++leaves;for(int j=0;j<n;++j)std::cout<<v[j]<<' ';std::cout<<'\n';return;}
  I off=0;for(int j=i+1;j<n;++j)off+=t[i][j]*v[j];
  // Solve both whole closed scalar inequalities, then visit their exact intersection high to low.
  I rr=root(std::min(A/w[i],B/u[i]));
  I low=std::max(-lim[i],-floor_div(rr+off,S)),hi=std::min(lim[i],floor_div(rr-off,S));
  if(!active)hi=std::min<I>(hi,0);
  for(I x=hi;x>=low;--x){
   v[i]=x;I a=x*S+off,aa=a*a;rec(i-1,A-aa*w[i],B-aa*u[i],active||x<0);
  }
 }
 int run(){
  if(!(std::cin>>n>>S>>cap)||n<1||n>64||S<=0||S>65536||cap<0||cap>5000000)return 2;
  budget=cap*S*S;for(int i=0;i<n;++i)std::cin>>w[i];for(int i=0;i<n;++i)std::cin>>u[i];for(int i=0;i<n;++i)std::cin>>lim[i];
  for(int i=0;i<n;++i){__int128 h=0;for(int j=0;j<n;++j){std::cin>>t[i][j];if(j>=i)h+=(__int128)std::abs(t[i][j])*lim[j];}
   if(!std::cin||w[i]<=0||u[i]<=0||lim[i]<0||t[i][i]!=S||h>=I(1)<<50)return 2;}
  auto begin=std::clock();rec(n-1,budget,budget,false);
  std::cerr<<visits<<' '<<leaves<<' '<<double(std::clock()-begin)/CLOCKS_PER_SEC<<'\n';return 0;
 }
};int main(){Walk a;return a.run();}
