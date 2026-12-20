#include <cstdint>
// Upper triangle marginal accumulation as in cooler.balance._marginalize.
extern "C" void marginal(const uint32_t* p, int64_t n, int col, const double* w,
                         double* sum, int lo, int hi) {
    for(int64_t i=0;i<n;i++,p+=4) {
        int a=p[0], b=p[1];
        if(a<lo || b>=hi || b-a<2) continue;
        double value= col<0 ? 1.0 : (p[col]* (w[a]*w[b]));
        sum[a]+=value; sum[b]+=value;
    }
}
