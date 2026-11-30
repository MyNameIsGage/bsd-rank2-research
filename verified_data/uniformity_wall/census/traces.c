/* Count the affine fibres 2y+1 = +/-sqrt(4*x^3+4*x^2-8*x+1).
   Each worker provides a zero-initialized table and distinct prime tags. */
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
int layer_dll_main(void *module, unsigned int event, void *reserved) {
    (void)module; (void)event; (void)reserved;
    return 1;
}
#else
#define EXPORT
#endif

static inline int add_mod(int x, int y, int p) {
    int z = x+y;
    return z>=p ? z-p : z;
}

EXPORT void count_traces(const int *primes, int count, int *tags, int *output) {
    for (int i=0; i<count; ++i) {
        int p=primes[i], square=0, step=1;
        for (int j=1; j<=(p-1)/2; ++j) {
            square=add_mod(square,step,p);
            step=add_mod(step,2,p);
            tags[square]=p;
        }
        int value=1, first=0, second=32%p, third=24%p, sum=0;
        for (int x=0; x<p; ++x) {
            if (value!=0) sum += tags[value]==p ? 1 : -1;
            value=add_mod(value,first,p);
            first=add_mod(first,second,p);
            second=add_mod(second,third,p);
        }
        output[i]=-sum;
    }
}
