#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>

using Mask = std::bitset<180>;
using Interval = std::pair<int,int>;
constexpr int grid=16;
constexpr int scale=100000000;
std::array<int,90*grid+1> sine_hi;
std::array<int,181> error_hi;

class Sieve {
    int step, count;
    Sieve* finer;
    std::vector<std::vector<std::vector<Interval>>> allowed;
    std::vector<std::vector<Mask>> triple;
    std::array<int,9> phase{}, first{}, last{};
    bool intervals_meet(Interval a, Interval b, Interval c) {
        return a.first+b.first<=c.second && a.second+b.second>=c.first;
    }
    bool triple_possible(int i,int j,int k) {
        for(auto a:allowed[i][j]) for(auto b:allowed[i][k]) for(auto c:allowed[j][k]) {
            if(intervals_meet(a,b,c)||intervals_meet(b,c,a)||intervals_meet(c,a,b))return true;
            if(a.first+b.first+c.first<=360 && a.second+b.second+c.second>=360)return true;
        }
        return false;
    }
    bool quad_possible(int i,int j,int k,int l) const {
        auto lower=[&](int a,int b){return allowed[a][b].empty()?1000:allowed[a][b].front().first;};
        int a=lower(i,j)+lower(k,l), b=lower(i,k)+lower(j,l), c=lower(i,l)+lower(j,k);
        return a+b+c-std::max({a,b,c})<=360;
    }
    bool search(int n, Mask possible) {
        ++nodes;
        if(n==9){
            ++leaves;
            if(finer) {
                int factor=step/finer->step;
                for(int i=0;i<9;i++){finer->first[i]=phase[i]*factor;finer->last[i]=(phase[i]+1)*factor-1;}
                return finer->search(0,Mask().set());
            }
            for(auto i:phase)std::cerr<<i<<" ";
            std::cerr<<"\n";
            return true;
        }
        int begin=std::max(first[n],n==0?0:phase[n-1]);
        for(int i=begin;i<=last[n];++i){
            if(!possible[i])continue;
            bool ok=true;
            for(int x=0;x<n&&ok;x++)for(int y=0;y<x&&ok;y++)for(int z=0;z<y;z++){
                if(!quad_possible(i,phase[x],phase[y],phase[z])){ok=false;break;}
            }
            if(!ok)continue;
            Mask next=possible;
            for(int j=0;j<n;j++)next&=triple[i][phase[j]];
            phase[n]=i;
            if(search(n+1,next))return true;
        }
        return false;
    }
public:
    uint64_t nodes=0, leaves=0;
    Sieve(int s,Sieve* next):step(s),count(180/s),finer(next),
        allowed(count,std::vector<std::vector<Interval>>(count)),
        triple(count,std::vector<Mask>(count)) {
        if(s<=0||180%s||(next && s%next->step))throw std::runtime_error("Bad phase grid");
        last.fill(count-1);
        for(int i=0;i<count;i++)for(int j=0;j<=i;j++){
            int difference=(i-j+1)*s*grid/2;
            int center=std::max(0,std::abs((i+j+1)*s-180)-s)*grid/2;
            auto &ranges=allowed[i][j];
            for(int d=0;d<180;d++){
                int a=std::max(0,center-error_hi[d]);
                int b=std::min(90*grid,difference+error_hi[179-d]);
                __int128 top=(__int128)20000*sine_hi[90*grid-a]*sine_hi[b];
                if(top<(__int128)7653*scale*scale)continue;
                if(ranges.empty()||ranges.back().second!=d)ranges.emplace_back(d,d+1);
                else ranges.back().second=d+1;
            }
            if(i!=j)allowed[j][i]=ranges;
        }
        for(int i=0;i<count;i++)for(int j=0;j<=i;j++)for(int k=0;k<=j;k++){
            if(!triple_possible(i,j,k))continue;
            triple[i][j].set(k);triple[j][i].set(k);triple[i][k].set(j);
            triple[k][i].set(j);triple[j][k].set(i);triple[k][j].set(i);
        }
    }
    bool run(){return search(0,Mask().set());}
};
int main(int argc,char**argv){
    int g,s,target;
    if(!(std::cin>>g>>s>>target)||g!=grid||s!=scale)return 2;
    for(auto& x:sine_hi)if(!(std::cin>>x)||x<0||x>scale)return 2;
    for(auto& x:error_hi)if(!(std::cin>>x)||x<0||x>90*grid)return 2;
    int fine=argc>1?std::atoi(argv[1]):1, coarse=argc>2?std::atoi(argv[2]):4;
    Sieve bottom(fine,nullptr), top(coarse,&bottom);
    bool found=top.run();
    std::cout<<"Belt "<<target<<" degrees, coarse "<<top.nodes<<"/"<<top.leaves<<", fine "<<bottom.nodes<<"/"<<bottom.leaves<<" (nodes/leaves). "<<(found?"UNRESOLVED":"EXCLUDED")<<"\n";
    return found?1:0;
}
