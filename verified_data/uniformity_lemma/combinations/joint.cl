/* The driver supplies a checked forward or reversed Manin-path routine. */
__kernel void moments(ulong offset, ulong stop, uint r, uint s,
                      __global const uchar *log_r, __global const uchar *log_s,
                      __global const char *edges, __global int *out) {
    uint id = get_global_id(0), lanes = get_global_size(0);
    ulong level = (ulong)r*s;
    int subtotal[26] = {0};
    for (ulong u=offset+id; u<stop; u+=lanes) {
        uint a = u%r, b = u%s;
        if (a==0 || b==0) continue;
        uint i=log_r[a], j=log_s[b];
#ifdef FORWARD
        i=(5u-i)%5u;
        j=(5u-j)%5u;
        int value=forward_path(level,u,edges);
#else
        int value=symbol(level,u,edges);
#endif
        subtotal[5*i+j]+=2*value;
        subtotal[25]+=2;
    }
    for (uint k=0;k<26;++k) out[k*lanes+id]+=subtotal[k];
}
