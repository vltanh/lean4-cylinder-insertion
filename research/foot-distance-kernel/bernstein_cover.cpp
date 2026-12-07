// Exact midpoint Bernstein subdivision. The caller provides downward-rounded
// coefficients of the three polynomials, each bounded in magnitude by 2^60.
#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <vector>

using I = std::int64_t;
struct Field {
    std::array<int,3> dims;
    std::vector<I> values;
    bool positive() const {
        return std::all_of(values.begin(),values.end(),[](I x){return x>0;});
    }
    std::array<Field,2> split(int axis) const {
        std::array<Field,2> children = {*this,*this};
        auto temp=values;
        int stride=1;
        for(int j=axis+1;j<3;j++)stride*=dims[j];
        const int length=dims[axis], block=length*stride;
        for(int step=1;step<length;step++) {
            const int limit=(length-step)*stride;
            for(std::size_t start=0;start<values.size();start+=block) {
                for(int i=0;i<limit;i++) {
                    const I sum=temp[start+i]+temp[start+i+stride];
                    temp[start+i]=sum/2-(sum<0 && sum%2!=0);
                }
                std::copy_n(temp.begin()+start, stride,
                            children[0].values.begin()+start+step*stride);
                std::copy_n(temp.begin()+start+limit-stride,stride,
                            children[1].values.begin()+start+limit-stride);
            }
        }
        return children;
    }
};

bool visit(const Field& target,const Field& clearance,const Field& region,
           int depth,I& boxes,int& deepest) {
    ++boxes;
    deepest=std::max(deepest,depth);
    if(clearance.positive() || region.positive() || target.positive())return true;
    if(depth==90)return false;
    const int axis=depth%3;
    auto d=clearance.split(axis),f=region.split(axis);
    auto h=target.split(axis);
    for(int side=0;side<2;side++)
        if(!visit(h[side],d[side],f[side],depth+1,boxes,deepest))return false;
    return true;
}

extern "C" int verify_cover(const I* co,const int* dims,I* total,int* deepest) {
    std::array<Field,3> fields;
    for(int i=0;i<3;i++){
        std::size_t count=1;
        for(int k=0;k<3;k++){
            int s=dims[3*i+k];
            if(s<1||s>65)return -1;
            fields[i].dims[k]=s;count*=s;
        }
        fields[i].values.assign(co,co+count);co+=count;
        for(I x:fields[i].values)if(x<=-(I(1)<<60)||x>=(I(1)<<60))return -1;
    }
    *total=0;*deepest=0;
    return visit(fields[0],fields[1],fields[2],0,*total,*deepest) ? 1 : 0;
}
