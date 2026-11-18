#pragma once
#include "data.hpp"

namespace sw {
struct Patch {
    Signature x{};
    float cn=0;
    int position=0;
};
struct PatchBank {
    vector<int> start;
    vector<Patch> points;
    static int cells(int length) {
        return length<10400 ? 0:std::min(128,length/5200);
    }
    explicit PatchBank(const Assembly &a):start(a.ctg.size()+1) {
        int64_t available=0;
        for(const auto &c:a.ctg) available+=cells(c.len);
        int64_t cap=std::min<int64_t>(56000,10500+a.bp/125000);
        int64_t used=0;
        for(int i=0;i<int(a.ctg.size());++i) {
            used+=cells(a.ctg[i].len);
            start[i+1]=available>cap ? used*cap/available:used;
        }
        points.resize(start.back());
    }
};
} // namespace sw
