// Pack each observed 5-kb pixel once per cell, retaining its raw multiplicity.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>
extern "C" {
void* gzopen(const char*, const char*);
char* gzgets(void*, char*, int);
int gzclose(void*);
}
int main(int argc, char** argv) {
    if (argc != 5 && argc != 6) return 2;
    std::ifstream sizes(argv[1]);
    std::string name;
    int length, total_bins=0, offset[24]{}, sizes_bp[24]{};
    auto chrom=[](const char* s) {
        if (std::strncmp(s,"chr",3)) throw std::runtime_error("Unexpected chromosome");
        int id=s[3]=='X' ? 23 : std::atoi(s+3);
        if (id<1 || id>23) throw std::runtime_error("Unexpected chromosome");
        return id;
    };
    while (sizes >> name >> length) {
        int id=chrom(name.c_str());
        offset[id]=total_bins; sizes_bp[id]=length;
        total_bins+=(length+4999)/5000;
    }
    auto file=gzopen(argv[2],"rb");
    if (!file) return 3;
    std::vector<uint64_t> keys;
    std::vector<uint32_t> local;
    char line[4096];
    while (gzgets(file,line,sizeof(line))) {
        if (line[0]=='#') continue;
        char *p=std::strchr(line,'\t');
        if (!p) return 4;
        int bins[2], ids[2];
        uint32_t positions[2];
        for(int i=0;i<2;i++) {
            int id=chrom(p+1); p=std::strchr(p+1,'\t');
            if(!p) return 5;
            long pos=std::strtol(p+1,&p,10);
            if(pos<1 || pos>sizes_bp[id] || *p!='\t') return 6;
            ids[i]=id; positions[i]=pos;
            bins[i]=offset[id]+(pos-1)/5000;
        }
        if(argc==6 && ids[0]==5 && ids[1]==5) {
            auto a=std::min(positions[0],positions[1]);
            auto b=std::max(positions[0],positions[1]);
            if(a>=157000000 && b<=160000000) {
                local.push_back(a); local.push_back(b);
            }
        }
        if(bins[0]>bins[1]) std::swap(bins[0],bins[1]);
        keys.push_back((uint64_t(bins[0])<<20)|bins[1]);
    }
    if(gzclose(file)!=0 || keys.size()!=std::stoull(argv[4])) return 7;
    std::sort(keys.begin(),keys.end());
    size_t i=0, n=0;
    while(i<keys.size()) {
        size_t j=i+1;
        while(j<keys.size() && keys[i]==keys[j]) ++j;
        if(j-i >= (1u<<20)) return 8;
        keys[n++]=(keys[i]<<20)|(j-i); i=j;
    }
    std::ofstream out(argv[3],std::ios::binary);
    out.write(reinterpret_cast<char*>(keys.data()),n*sizeof(uint64_t));
    if(argc==6) {
        std::ofstream contacts(argv[5],std::ios::binary);
        contacts.write(reinterpret_cast<char*>(local.data()),local.size()*sizeof(uint32_t));
        if(!contacts.good()) return 10;
    }
    return out.good()?0:9;
}
