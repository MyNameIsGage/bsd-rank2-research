/* Forward continued-fraction path from infinity to a/r. This kernel records
   signed integer bins before any weight or reduction modulo q. */
inline ulong exact_quotient(ulong x, ulong y, ulong *remainder) {
    ulong k=convert_ulong_rtz(convert_float(x)*native_recip(convert_float(y)));
    long left=(long)x-(long)(k*y);
    if (left<0) { --k; left+=(long)y; }
    else if (left>=(long)y) { ++k; left-=(long)y; }
    if (left<0 || left>=(long)y) { k=x/y; left=(long)(x-k*y); }
    *remainder=(ulong)left;
    return k;
}

inline uint level_residue(ulong x) {
    return ((uint)x%389u+(uint)(x>>32)*(uint)(4294967296UL%389UL))%389u;
}

inline int forward_path(ulong r, ulong a, __global const char *edges) {
    uint previous=0, current=1;
    int symbol=0;
    while (a) {
        ulong rem;
        ulong k=exact_quotient(r,a,&rem);
        uint next=(previous+level_residue(k)*current)%389u;
        symbol+=edges[current*389u+next];
        previous=current; current=next;
        r=a; a=rem;
    }
    return symbol;
}

__kernel void moments(ulong r, uint q, uint g, ulong reflection, ulong first,
                      ulong end, ulong stride, ulong offset, uint take,
                      __global ulong *seeds, __global const char *edges,
                      __global long *bins) {
    uint id=get_global_id(0), lanes=get_global_size(0);
    ulong i=(ulong)id*stride+offset, a=seeds[id];
    ulong limit=min(end,i+take), n=(r-1)/2;
    uint j=(i+first)%q, opposite=(reflection%q+q-j)%q;
    for (;i<limit;++i) {
        int value=2*forward_path(r,a,edges);
        bins[j*lanes+id]+=value;
        if (2*i+(reflection&1)!=n && !(i==0 && !(reflection&1)))
            bins[opposite*lanes+id]+=value;
        j=(j+1==q) ? 0 : j+1;
        opposite=opposite ? opposite-1 : q-1;
        ulong rem;
        exact_quotient(a*g,r,&rem);
        a=rem;
    }
    seeds[id]=a;
}
