// Expand only the first-layer domains. Keep the joint five-site rim test.
// Input lines: compressed shape (15 T/Q characters) and its 15 mask digits.
#define H82_FULL_LINKS_LIBRARY
#include "parquet_c5_h82_next_links_joint_full.cpp"
#include <fstream>

int main(int argc, char **argv) {
    if (argc != 3) return 2;
    std::ifstream lengths(argv[1], std::ios::binary);
    if (!lengths.read(reinterpret_cast<char *>(h82::lengths.data()), h82::lengths.size())) return 2;
    exact::prepare(argv[2]);
    std::string shape, masks;
    while (std::cin >> shape >> masks) {
        if (shape.size()!=15 || masks.size()!=15) return 2;
        std::array<int,15> slots{};
        auto enumerate = [&](auto &&self, int s) -> void {
            if (s<15) {
                const auto mask=std::stoi(masks.substr(s,1),nullptr,16);
                for (int v=0;v<4;++v) if (mask&(1<<v)) {
                    slots[s]=v;
                    self(self,s+1);
                }
                return;
            }
            exact::Test test;
            for (int i=0;i<5;++i) {
                test.p[i]=slots[3*i]!=0;
                test.opts[i]={4*slots[3*i+1]+slots[3*i+2]};
            }
            test.walk(0);
            if (!test.found[1]) return;
            std::cout<<shape;
            for (int v:slots) std::cout<<' '<<v;
            std::cout<<'\n';
        };
        enumerate(enumerate,0);
    }
}
