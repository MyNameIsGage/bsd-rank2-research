/* The input u=g^j represents the cusp ±u^(-1)/r. Euclidean remainders
   in reverse order are its consecutive convergent denominators. */
inline ulong remainder_exact(ulong x, ulong y) {
    ulong estimate = convert_ulong_rtz(convert_float(x) * native_recip(convert_float(y)));
    long rem = (long)(x-estimate*y);
    if (rem < 0) rem += y;
    if (rem >= (long)y) rem -= y;
    return (rem < 0 || rem >= (long)y) ? x % y : (ulong)rem;
}

inline uint at_level(ulong x) {
    return ((uint)x % 389u + (uint)(x >> 32) * (uint)(4294967296UL % 389UL)) % 389u;
}

inline int symbol(ulong r, ulong u, __global const char *pairs) {
    uint i = at_level(r), k = at_level(u);
    int value = 0;
    while (u > 1) {
        value += pairs[i*389+k];
        ulong next = remainder_exact(r,u);
        r = u;
        u = next;
        i = k;
        k = at_level(u);
    }
    return value + pairs[i*389+1];
}

__kernel void moments(ulong r, uint q, uint g, ulong t, ulong first, ulong end,
                      ulong stride, ulong offset, uint take,
                      __global ulong *seeds, __global const char *pairs,
                      __global long *group_totals) {
    uint id = get_global_id(0), lane = get_local_id(0);
    ulong j = first + (ulong)id*stride + offset;
    ulong lim = min(end, j+take);
    ulong n = (r-1)/2, a = seeds[id];
    uint x = j%q, y = (t%q+q-x)%q;
    int s0=0, s1=0, s2=0;
    for (; j<lim; ++j) {
        int m = 2*symbol(r,a,pairs);
        int paired = (2*j != t && 2*j != t+n);
        s0 += m*(1+paired);
        s1 += m*(int)(x+paired*y);
        s2 += m*(int)((x*(x-1)/2)%q + paired*((y*(y-1)/2)%q));
        x = (x+1 == q) ? 0 : x+1;
        y = y==0 ? q-1 : y-1;
        /* The generator is small. An approximate quotient gets corrected
           in integers, including the exact fallback in remainder_exact. */
        a = remainder_exact(a*g,r);
    }
    seeds[id]=a;
    __local long totals[3][64];
    totals[0][lane]=s0; totals[1][lane]=s1; totals[2][lane]=s2;
    barrier(CLK_LOCAL_MEM_FENCE);
    for (uint width=32;width;width>>=1) {
        if (lane<width) for(uint k=0;k<3;k++) totals[k][lane]+=totals[k][lane+width];
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    if (!lane) for(uint k=0;k<3;k++)
        group_totals[get_group_id(0)*3+k] += totals[k][0];
}
