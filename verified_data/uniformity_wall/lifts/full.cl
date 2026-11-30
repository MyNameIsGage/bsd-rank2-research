/* The build driver prepends the certified remainder_exact and symbol helpers
   from mt_sweep/gpu_moment.cl. All words below are unsigned modulo 2^64. */
typedef struct { ulong low, high; } wide;

inline wide add_wide(wide a, wide b) {
    wide c;
    c.low = a.low + b.low;
    c.high = a.high + b.high + (c.low < a.low);
    return c;
}

inline wide signed_word(long x) {
    wide a = {(ulong)x, x < 0 ? ~(ulong)0 : 0UL};
    return a;
}

inline wide scaled_square(ulong x, int factor) {
    ulong low = x*x, high = mul_hi(x,x), scale = (ulong)abs(factor);
    wide a = {low*scale, mul_hi(low,scale) + high*scale};
    if (factor < 0) {
        a.low = -a.low;
        a.high = ~a.high + (a.low == 0);
    }
    return a;
}

inline long weight(uint x) {
    return (long)x*(x-1L)/2;
}

__kernel void moments(ulong r, uint q, uint sylow, uint g, ulong t, ulong first,
                      ulong end, ulong stride, ulong offset, uint take,
                      __global ulong *seeds, __global const char *pairs,
                      __global ulong *totals) {
    uint id = get_global_id(0);
    ulong j = first + (ulong)id*stride + offset;
    ulong limit = min(end,j+take), n = (r-1)/2, a = seeds[id];
    wide square = {0,0}, linear = {0,0};
    long projected=0, primary=0, symbols=0;
    while(j < limit) {
        ulong j0=j, y0=(t+n-j)%n;
        /* Both affine indices j0+i, y0-i stay in [0,n) in this segment. */
        uint count=(uint)min(limit-j,y0+1);
        uint x=j0%q, y=y0%q, u=j0%sylow, v=y0%sylow;
        int s0=0,s1=0,s2=0,z0=0,z1=0,z2=0;
        for (int i=0; i<(int)count; ++i,++j) {
            int m = 2*symbol(r,a,pairs);
            int other = (2*j == t || 2*j == t+n) ? 0 : m;
            s0+=m; s1+=i*m; s2+=i*i*m;
            z0+=other; z1+=i*other; z2+=i*i*other;
            projected+=m*weight(x)+other*weight(y);
            primary+=m*weight(u)+other*weight(v);
            x = x+1 == q ? 0 : x+1; y = y ? y-1 : q-1;
            u = u+1 == sylow ? 0 : u+1; v = v ? v-1 : sylow-1;
            a = remainder_exact(a*g,r);
        }
        symbols+=s0+z0;
        linear=add_wide(linear,signed_word((long)j0*s0+s1+(long)y0*z0-z1));
        square=add_wide(square,scaled_square(j0,s0));
        square=add_wide(square,scaled_square(y0,z0));
        square=add_wide(square,signed_word(2L*((long)j0*s1-(long)y0*z1)+(long)s2+z2));
    }
    seeds[id]=a;
    __global ulong *out=totals+7*id;
    wide old_linear = {out[0],out[1]}, old_square = {out[2],out[3]};
    linear=add_wide(old_linear,linear); square=add_wide(old_square,square);
    out[0]=linear.low; out[1]=linear.high; out[2]=square.low; out[3]=square.high;
    out[4]+=(ulong)projected; out[5]+=(ulong)primary; out[6]+=(ulong)symbols;
}
