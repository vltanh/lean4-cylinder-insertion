// Exact midpoint Bernstein subdivision. The caller provides downward-rounded
// coefficients of the three polynomials, each bounded in magnitude by 2^60.
#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <vector>
#include <utility>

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

// For each index require h_i + lambda*d_i > 0 with one lambda >= 0.
// At d <= 0 this proves h > 0, since the two arrays use the same basis.
bool combined_positive(const Field& h,const Field& d) {
    I lower_num=0,lower_den=1,upper_num=0,upper_den=0;
    for(std::size_t i=0;i<h.values.size();++i){
        I x=h.values[i],y=d.values[i];
        if(y>0 && x<=0){
            if((__int128)(-x)*lower_den>(__int128)lower_num*y){
                lower_num=-x;lower_den=y;
            }
        }else if(y<0){
            if(x<=0)return false;
            if(upper_den==0 || (__int128)x*upper_den<(__int128)upper_num*(-y)){
                upper_num=x;upper_den=-y;
            }
        }else if(y==0 && x<=0)return false;
        if(upper_den && (__int128)lower_num*upper_den>=(__int128)upper_num*lower_den)return false;
    }
    return true;
}

// Form a quadratic lower bound along each Bernstein fiber. The elevation
// of the three coefficients u,b,v has i-th numerator
// (d-i)(d-i-1)u + 2i(d-i)b + i(i-1)v, with denominator d(d-1).
Field quadratic_minorant(const Field& f, int axis) {
    const int d=f.dims[axis]-1;
    if(d<=2)return f;
    int stride=1;
    for(int j=axis+1;j<3;++j)stride*=f.dims[j];
    Field out=f;
    out.dims[axis]=3;
    out.values.resize(f.values.size()/f.dims[axis]*3);
    const int n=d*(d-1), middle=d/2, mid_weight=2*middle*(d-middle);
    using W=__int128;
    for(std::size_t k=0, dest=0;k<f.values.size();k+=(d+1)*stride,dest+=3*stride) {
        for(int col=0;col<stride;++col) {
            const I* x=f.values.data()+k+col;
            I u=x[0], v=x[d*stride];
            auto residual=[&](int i) {
                return W(n)*x[i*stride]-W((d-i)*(d-i-1))*u-W(i*(i-1))*v;
            };
            W r=residual(middle);
            W b=r/mid_weight-(r<0 && r%mid_weight!=0), shift=0;
            for(int i=1;i<d;++i)
                shift=std::max(shift,W(2*i*(d-i))*b-residual(i));
            shift=(shift+n-1)/n;
            if(std::min({W(u),b,W(v)})-shift<=-(W(1)<<60)
                    || std::max({W(u),b,W(v)})-shift>=(W(1)<<60)) {
                // A constant minimum also bounds every value on this fiber.
                for(int i=1;i<=d;++i)u=std::min(u,x[i*stride]);
                v=u;b=u;shift=0;
            }
            out.values[dest+col]=I(W(u)-shift);
            out.values[dest+col+stride]=I(b-shift);
            out.values[dest+col+2*stride]=I(W(v)-shift);
        }
    }
    return out;
}

bool cone_visit(const std::vector<Field>& fields,int depth,I& total,int& deepest, int limit=90) {
    ++total;
    deepest=std::max(deepest,depth);
    for(const auto& f:fields) if(f.positive())return true;
    for(std::size_t i=1;i<fields.size();++i)
        if(combined_positive(fields[0],fields[i]))return true;
    if(depth==limit)return false;
    if(fields[0].dims[0]>=37 && depth%3==0) {
        std::vector<Field> small;
        for(const auto& f:fields)
            small.push_back(quadratic_minorant(quadratic_minorant(quadratic_minorant(f,2),1),0));
        I probe_count=0;
        if(cone_visit(small,depth,probe_count,deepest,std::min(limit,depth+21)))return true;
    }
    std::array<std::vector<Field>,2> child;
    for(const auto& f:fields){
        auto pair=f.split(depth%3);
        for(int j=0;j<2;j++)child[j].push_back(std::move(pair[j]));
    }
    return cone_visit(child[0],depth+1,total,deepest,limit) &&
           cone_visit(child[1],depth+1,total,deepest,limit);
}

extern "C" int verify_cone(const I* co,const int* dims,I* total,int* deepest,int number) {
    if(number<2 || number>3)return -1;
    std::vector<Field> fields(number);
    for(auto& f:fields){
        std::size_t count=1;
        for(int k=0;k<3;k++){
            if(dims[k]<1 || dims[k]>65)return -1;
            f.dims[k]=dims[k];count*=dims[k];
        }
        f.values.assign(co,co+count);co+=count;
        for(I x:f.values)if(x<=-(I(1)<<60)||x>=(I(1)<<60))return -1;
    }
    *total=0;*deepest=0;
    return cone_visit(fields,0,*total,*deepest) ? 1 : 0;
}
