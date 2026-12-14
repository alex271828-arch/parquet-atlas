// plantri emits each simple three-connected plane map once, up to reflection.
// Whole quadrilateral words mark its corners. Only necessary tests precede output.
#include "../pp_stratum/rules.hpp"
#include "../pp40_blind/six_contacts/polygon_hinges.hpp"
#include <climits>

namespace {
// The largest permitted strata can exceed any fixed-width census counter.
using Count = unsigned long long;
void increment(Count& value) {
    if (++value == 0) throw std::overflow_error("census counter overflow");
}
Count hosts=0,selected=0,nodes=0,markings=0,folded=0,length_pass=0,emitted=0,early_rejected=0;
bool early=true;
// A wildcard represents an unmarked quadrilateral corner. A convex endpoint
// can only realize a fold inside the hull of its allowable refinements.
using Range=six_strict_edges::Interval;
const std::array<Range,6250>& partial_ranges() {
    static const auto table=[]{
        std::array<Range,6250> out;
        out.fill({1,0});
        for(int len:{3,4,5}){
            int words=1<<(2*len);
            for(int w=0;w<words;++w){
                int code=words+w;
                auto r=code<int(std::size(six_strict_edges::intervals)) ?
                       six_strict_edges::intervals[code]:Range{1,0};
                if(r.low>r.high)continue;
                for(int mask=0;mask<(1<<len);++mask){
                    int key=1;bool valid=true;
                    for(int k=0;k<len;++k){
                        int digit=(w>>(2*(len-k-1)))&3;
                        if(mask&(1<<k)){if(digit==2){valid=false;break;}digit=4;}
                        key=5*key+digit;
                    }
                    if(!valid)continue;
                    auto& h=out[key];
                    if(h.low>h.high)h=r;
                    else {h.low=std::min(h.low,r.low);h.high=std::max(h.high,r.high);}
                }
            }
        }
        return out;
    }();
    return table;
}
int target_p=-1;
int target_q=-1;
int target_t=-1;
std::array<int,4> target_kind = {-1,-1,-1,-1};
int optional_count(const char* key) {
    const char* value=std::getenv(key);
    return value ? std::stoi(value) : -1;
}
using CornerIndex=std::pair<int,int>;
struct LabeledMap {
    Body body;
    std::vector<int> quadrangles, sums;
    std::vector<std::array<std::vector<CornerIndex>,2>> endpoints;
    std::map<std::string,std::string> representatives;
    struct Change {int edge,end,pos,place;};
    std::vector<std::vector<Change>> changes;
    std::vector<std::vector<int>> affected;
    std::vector<std::array<int,2>> codes;

    explicit LabeledMap(int n):sums(n,0) {}
    void add(int n,const unsigned char* vs) {
        int k=n==3?0:(n==4?1:4);
        if(n==4)quadrangles.push_back(body.size());
        body.push_back({k,{vs,vs+n},words[k]});
        for(int i=0;i<n;++i)sums[vs[i]]+=n==5?108:60;
    }
    void prepare() {
        std::map<std::pair<int,int>,CornerIndex> darts;
        for(int f=0;f<int(body.size());++f) {
            const auto& s=body[f].v;
            for(int j=0;j<int(s.size());++j)darts[{s[j],s[(j+s.size()-1)%s.size()]}]={f,j};
        }
        for(const auto& [edge,corner]:darts)if(edge.first<edge.second){
            std::array<std::vector<CornerIndex>,2> ends;
            for(int i=0;i<2;++i){
                int v=i?edge.second:edge.first, neighbor=i?edge.first:edge.second;
                auto first=darts.at({v,neighbor}),c=first;
                do {
                    ends[i].push_back(c);
                    const auto& vs=body[c.first].v;
                    c=darts.at({v,vs[(c.second+1)%vs.size()]});
                }while(c!=first);
            }
            endpoints.push_back(std::move(ends));
        }
    }
    bool partial_ok(int edge) const {
        const auto& table=partial_ranges();
        auto a=table[codes[edge][0]],b=table[codes[edge][1]];
        return std::max(a.low,b.low)<=std::min(a.high,b.high);
    }
    bool prepare_early() {
        changes.resize(body.size());affected.resize(body.size());
        std::vector<uint64_t> bit(body.size()), needed;
        uint64_t remaining=(uint64_t(1)<<quadrangles.size())-1;
        for(size_t i=0;i<quadrangles.size();++i)bit[quadrangles[i]]=uint64_t(1)<<i;
        for(size_t e=0;e<endpoints.size();++e){
            codes.push_back({1,1});
            uint64_t deps=0;
            for(int side=0;side<2;++side){
                int place=1;
                const auto& end=endpoints[e][side];
                for(auto it=end.rbegin();it!=end.rend();++it,place*=5){
                    auto [f,j]=*it;
                    if(bit[f]){
                        changes[f].push_back({int(e),side,j,place});
                        if(affected[f].empty() || affected[f].back()!=int(e))affected[f].push_back(int(e));
                        deps|=bit[f];
                    }
                }
                for(auto [f,j]:end)codes.back()[side]=5*codes.back()[side]+(bit[f]?4:body[f].w[j]);
            }
            if(!partial_ok(e))return false;
            needed.push_back(deps);
        }
        // Prefer faces completing the most edge tests. Ties favor tests with
        // the fewest other unresolved faces. Every marking is still attempted.
        std::vector<int> order;
        while(remaining){
            int best=-1,score=-1;
            for(auto mask=remaining;mask;mask&=mask-1){
                int f=quadrangles[__builtin_ctzll(mask)],value=0;
                for(int e:affected[f]){
                    int k=__builtin_popcountll(needed[e]&remaining);
                    value+=k==1?64:(k==2?8:1);
                }
                if(value>score){best=f;score=value;}
            }
            order.push_back(best);remaining^=bit[best];
        }
        quadrangles=std::move(order);
        return true;
    }
    void change(int f,int k,int direction) {
        for(const auto& d:changes[f])
            codes[d.edge][d.end]+=direction*d.place*(sym_words[k][d.pos]-4);
    }
    void emit() const {
        std::vector<std::pair<std::string,std::string>> entries;
        for(const auto& [key,packed]:representatives)entries.emplace_back(packed,key);
        std::sort(entries.begin(),entries.end());
        for(const auto& [packed,key]:entries){
            increment(emitted);
            std::cout<<hex(key)<<' '<<hex(packed)<<'\n';
        }
    }
    bool common_hinges() const {
        for(const auto& edge:endpoints) {
            int low=0,high=INT_MAX;
            for(const auto& end:edge) {
                int code=1;
                for(auto [f,j]:end)code=4*code+body[f].w[j];
                if(code>=int(std::size(six_strict_edges::intervals)))return false;
                auto r=six_strict_edges::intervals[code];
                low=std::max(low,int(r.low));high=std::min(high,int(r.high));
            }
            if(low>high)return false;
        }
        return true;
    }
    static std::string hex(const std::string& raw) {
        static const char digits[]="0123456789abcdef";
        std::string result;result.reserve(2*raw.size());
        for(unsigned char c:raw){result.push_back(digits[c>>4]);result.push_back(digits[c&15]);}
        return result;
    }
    void visit(int depth,std::array<int,4>& counts) {
        increment(nodes);
        int z=counts[3];
        int remaining=int(quadrangles.size())-depth;
        // Unit oriented tangents cancel on every allowed face except Z. A single
        // trapezoid therefore cannot occur on a closed body. A pass Z map has >=2.
        if(z+remaining<2)return;
        for(int kind=1;kind<=3;++kind)
            if(target_kind[kind]>=0 && (counts[kind]>target_kind[kind] ||
                                       counts[kind]+remaining<target_kind[kind])) return;
        if(depth==int(quadrangles.size())) {
            increment(markings);
            if(!early && !common_hinges())return;
            increment(folded);
            if(blind_lengths::check(body))return;
            increment(length_pass);
            std::string key=map_key(body,true);
            std::string packed=pack(body);
            auto [it,fresh]=representatives.emplace(std::move(key),packed);
            if(!fresh && packed<it->second)it->second=std::move(packed);
            return;
        }
        auto& f=body[quadrangles[depth]];
        for(int k=0;k<7;++k) {
            bool positive=true;
            for(int j=0;j<4;++j)if(sums[f.v[j]]+angle[sym_words[k][j]]-60>=360)positive=false;
            if(!positive)continue;
            int slot=quadrangles[depth];
            if(early){
                change(slot,k,1);
                if(!std::all_of(affected[slot].begin(),affected[slot].end(),[&](int e){return partial_ok(e);})){
                    change(slot,k,-1);increment(early_rejected);continue;
                }
            }
            f.kind=k==0?1:(k<=2?2:3);
            f.w.assign(sym_words[k].begin(),sym_words[k].end());
            for(int j=0;j<4;++j)sums[f.v[j]]+=angle[f.w[j]]-60;
            ++counts[f.kind];
            visit(depth+1,counts);
            --counts[f.kind];
            if(early)change(slot,k,-1);
            for(int j=0;j<4;++j)sums[f.v[j]]-=angle[f.w[j]]-60;
        }
    }
};
}
extern "C" void az345_host(int n,int nf,const unsigned char* sizes,const unsigned char* cycles,
                           int, const unsigned char*,int){
    increment(hosts);
    const bool dual=std::getenv("PASS_Z_DUAL")!=nullptr;
    if(target_p<0){
        early=!std::getenv("PASS_Z_BASELINE");
        target_p=optional_count("PASS_Z_P");target_q=optional_count("PASS_Z_Q");
        target_t=optional_count("PASS_Z_T");
        target_kind={-1,optional_count("PASS_Z_R"),optional_count("PASS_Z_A"),optional_count("PASS_Z_Z")};
        if(target_p<0)throw std::invalid_argument("missing pentagon target");
    }
    // In dual mode these arrays will hold the marked body's actual facet cycles.
    std::array<unsigned char,60> dual_sizes{};
    std::array<unsigned char,300> dual_cycles{};
    int original_v=n,original_f=nf;
    if(dual){
        original_v=nf;original_f=n;
        if(original_v!=optional_count("PASS_Z_V"))return;
        const unsigned char* cursor=cycles;
        for(int g=0;g<nf;++g)for(int k=0;k<sizes[g];++k)++dual_sizes[*cursor++];
    }
    const unsigned char* fs=dual?dual_sizes.data():sizes;
    int p=std::count(fs,fs+original_f,5),q=std::count(fs,fs+original_f,4),t=original_f-p-q;
    if(p!=target_p || q<2 || (target_q>=0 && q!=target_q) || (target_t>=0 && t!=target_t))return;
    increment(selected);
    if(dual){
        // Around an original facet v walk the incident dual faces in cyclic
        // order. If g goes through v -> t, the next dual face uses t -> v.
        short owner[60][60];
        short neighbor[60][60];
        short first[60];
        const unsigned char* face=cycles;
        for(int g=0;g<nf;++g){
            for(int j=0;j<sizes[g];++j){
                int v=face[j],w=face[(j+1)%sizes[g]];
                owner[v][w]=g;neighbor[v][g]=w;first[v]=g;
            }
            face+=sizes[g];
        }
        int at=0;
        for(int v=0;v<n;++v){
            int g=first[v];
            for(int j=0;j<dual_sizes[v];++j){
                dual_cycles[at++]=g;g=owner[neighbor[v][g]][v];
            }
            if(g!=first[v])throw std::logic_error("dual face did not close");
        }
        cycles=dual_cycles.data();
    }
    LabeledMap map(original_v);
    for(int i=0;i<original_f;++i){map.add(fs[i],cycles);cycles+=fs[i];}
    if(*std::max_element(map.sums.begin(),map.sums.end())>=360)return;
    map.prepare();
    if(early && !map.prepare_early()){increment(early_rejected);return;}
    std::array<int,4> counts{};
    map.visit(0,counts);map.emit();
}
extern "C" void az345_summary(int,int,int) {
    std::cerr<<"PASS_Z_COUNTS {\"hosts\":"<<hosts<<",\"selected\":"<<selected
             <<",\"marking_nodes\":"<<nodes<<",\"early_fold_rejections\":"<<early_rejected
             <<",\"terminal_markings\":"<<markings<<",\"common_hinges\":"<<folded
             <<",\"length_filter\":"<<length_pass<<",\"candidates\":"<<emitted<<"}\n";
}
