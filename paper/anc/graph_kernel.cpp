// Local kernel for check_graph.py. Write sparse integer tables to the pipe.
// Bits 0,1,2 represent -,0,+ and give slot counts. No walk-count formula here.
#include <cstdint>
#include <cstdio>
#include <vector>
#include <algorithm>
#include <cassert>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif
using u128=unsigned __int128;
template <int n>
void graph(){
constexpr int mid=n/2;
    int pow3[n+1];
    int jump[9] = {};
    auto putint=[](int value){fwrite(&value,4,1,stdout);};
    auto putmass=[](u128 value){fwrite(&value,16,1,stdout);};
    pow3[0]=1;
    for(int i=1;i<=n;i++)pow3[i]=pow3[i-1]*3;
    // New code minus old, left digit is least significant.
    jump[4]=-2; jump[2]=2; jump[5]=2; jump[7]=-2;
    std::vector<bool> seen(pow3[n]);
    std::vector<int> todo;
    int total=0, edges=0, biggest=0, parts=0;
    for(int root=0;root<pow3[n];root++){
        if(seen[root])continue;
        seen[root]=true;
        todo.clear();todo.push_back(root);parts++;
        int label=-1;
        u128 mass=0, bins[n+2][2*n]={};
        for(size_t q=0;q<todo.size();q++){
            int code=todo[q], rem=code, last=-1;
            int depth=0, dry=0, slots=0;
            int pos[n];
            u128 wt=1;
            for(int j=0;j<n;j++){
                int x=rem%3; rem/=3;
                if(x==0){if(depth==0)dry|=1<<j;else depth--;wt<<=3;}
                if(x==2)depth++;
                if(x==1){pos[j]=slots;wt*=55;}else pos[j]=-1;
                slots+=x;
                if(j){
                    int step=jump[last+3*x];
                    if(step){
                        int next=code+step*pow3[j-1];edges++;
                        if(!seen[next]){seen[next]=true;todo.push_back(next);}
                    }
                }
                last=x;
            }
            int key=(dry<<5)+depth;
            if(label==-1)label=key;
            assert(key==label);
            mass+=wt;
            for(int i=0;i<n;i++)if(pos[i]>=0)bins[i][pos[i]]+=wt;
            if(pos[0]>=0 && pos[mid]>=0 && pos[n-1]>=0){
                assert(pos[0]==0 && pos[n-1]==slots-1);
                bins[n][pos[mid]]+=wt;
            }
            if(pos[mid-1]>=0 && pos[mid]>=0){
                assert(pos[mid]==pos[mid-1]+1);
                bins[n+1][pos[mid]]+=wt;
            }
        }
        int len=(int)todo.size();biggest=std::max(biggest,len);total+=len;
        putint(label);putint(len);putmass(mass);
        for(int i=0;i<n+2;i++)for(int k=0;k<2*n;k++)if(bins[i][k]){
            putint(1+2*n*i+k); putmass(bins[i][k]);
        }
        putint(0);
    }
    putint(-1);putint(total);putint(edges);putint(biggest);putint(parts);
}
int main(){
#ifdef _WIN32
    _setmode(_fileno(stdout), _O_BINARY);
#endif
    graph<3>(); graph<4>(); graph<5>(); graph<6>(); graph<7>();
    graph<8>(); graph<9>(); graph<10>(); graph<11>(); graph<12>();
    graph<13>(); graph<14>(); graph<15>(); graph<16>(); graph<17>();
    return 0;
}
