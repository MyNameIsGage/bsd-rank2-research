// Compile on Windows with .NET Framework csc /optimize+ /r:System.Numerics.dll.
// Input: the integral connected-period Manin table and the documented BSDROWS1 cache.
// Usage: independent_moments.exe prime data_directory [parallelism] [number_of_k_blocks]
using System;
using System.Diagnostics;
using System.IO;
using System.Linq;
using System.Numerics;
using System.Security.Cryptography;
using System.Text.RegularExpressions;
using System.Threading.Tasks;

class IndependentMoments {
    const int N = 389;
    static int p, q, alphaInverse, a2, a3, half;
    static int[] inverseN, inverseP, inverseQ, baseLog, manin, baseCusp;
    static ushort[][] rows;
    static int Rem(long x, int m) { int r = (int)(x % m); return r < 0 ? r + m : r; }
    static int Inv(int x, int m) {
        long a=x,b=m,u=1,v=0;
        while(b!=0){long d=a/b,t=a-d*b;a=b;b=t;t=u-d*v;u=v;v=t;}
        if(a!=1) throw new Exception("Nonunit"); return Rem(u,m);
    }
    static string Hash(string file) {
        using(var sha=SHA256.Create()) using(var f=File.OpenRead(file))
            return BitConverter.ToString(sha.ComputeHash(f)).Replace("-","").ToLowerInvariant();
    }
    static int LogStep(long h) {
        // log(1+p*h) / log(1+p), to absolute precision p^2.
        int low=Rem(h,p);
        int delta=Rem((long)(1-low)*low*((p+1)/2),p);
        return Rem(h+(long)p*delta,q);
    }
    static int BaseLog(int a) {
        BigInteger p3=(BigInteger)p*p*p;
        BigInteger power=BigInteger.ModPow(a,p-1,p3);
        return Rem((long)LogStep((long)((power-1)/p))*Inv(p-1,q),q);
    }
    // g carries infinity to the preceding convergent and zero to the current one.
    // Its first column is negated when necessary to make determinant +1.
    static int ScalarCusp(long top, long bottom) {
        long oldD=1,prevD=0;
        int sign=1, total=0;
        while(bottom!=0){
            long quotient=top/bottom, next=top%bottom;
            long curD=oldD+quotient*prevD;
            int cm=Rem(sign*prevD,N);
            int row=cm==0?N:(int)(curD%N)*inverseN[cm]%N;
            total+=manin[row]; oldD=prevD;prevD=curD;top=bottom;bottom=next;sign=-sign;
        }
        return total;
    }
    static void BothCusps(int b, out int scalar, out int weighted) {
        int top=b,bottom=q;
        int olderN=0,prevN=1,olderD=1,prevD=0,sign=1;
        int ordinary=0;
        long hecke=0;
        while(bottom!=0){
            int d=top/bottom, next=top-d*bottom;
            int curN=olderN+d*prevN,curD=olderD+d*prevD;
            int c=sign*prevD, a=sign*prevN, cm=c%N;
            if(cm<0)cm+=N;
            int row=cm==0?N:(curD%N)*inverseN[cm]%N;
            ordinary+=manin[row];
            // h = g v_row^{-1}. For infinity the representative is the identity.
            int A,B,C,D;
            if(row==N){A=a%p;B=curN%p;C=c%p;D=curD%p;}
            else {A=(int)(((long)row*a-curN)%p);B=a%p;C=(int)(((long)row*c-curD)%p);D=c%p;}
            ushort[] values=rows[row];
            if(C==0){
                hecke+=((long)A*values[1]-(long)B*values[0])*inverseP[D<0?D+p:D]%p;
            } else {
                int ci=inverseP[C<0?C+p:C];
                int pole=(D*ci)%p;if(pole<0)pole+=p;
                int sum=values[0]+values[2]-values[3+pole];
                // H(x) in the cache is sum B_u/(u-x), u!=x.
                hecke-=((long)A*sum+(long)ci*values[3+p+pole])*ci%p;
            }
            olderD=prevD;prevD=curD;olderN=prevN;prevN=curN;
            top=bottom;bottom=next;sign=-sign;
        }
        scalar=ordinary;weighted=Rem(hecke,p);
    }
    struct Terms { public long first,second,weight1,weight2; }
    static Terms Block(int k) {
        long first=0,second=0,weight1=0,weight2=0;
        for(int a=1; a<p; ++a){
            int b=k*p+a, s,w; BothCusps(b,out s,out w);
            int j=(baseLog[a]+LogStep((long)k*inverseQ[a]%q))%q;
            int mass=Rem((long)a2*s-(long)a3*baseCusp[a],q);
            int correction=Rem((long)a3%p*inverseP[a]%p*w,p);
            first+=(long)mass*j%q;
            second+=(long)mass*((long)j*j%q)%q;
            weight1+=correction;
            weight2+=(2L*(j%p)*correction)%p;
        }
        return new Terms{first=first%q,second=second%q,weight1=weight1%p,weight2=weight2%p};
    }
    static void DirectSmall(int m1,int m2) {
        int mod=p*q;
        int[] exponent=new int[mod];
        for(int r=1;r<p;r++){
            long u=(long)BigInteger.ModPow(r,q,mod);
            for(int j=0;j<q;j++){exponent[u]=j;u=u*(p+1)%mod;}
        }
        int raw1=0,raw2=0;
        int a4=Rem((long)a3*alphaInverse,q);
        for(int x=1;x<mod;x++) if(x%p!=0){
            int mass=Rem((long)a3*ScalarCusp(x,mod)-(long)a4*ScalarCusp(x%q,q),q);
            int e=exponent[x];raw1=Rem(raw1+(long)e*mass,q);
            raw2=Rem(raw2+(long)e*e%q*mass,q);
        }
        Console.WriteLine("direct_depth3_raw_moments={0},{1}",raw1,raw2);
        if(m1!=raw1||m2!=raw2)throw new Exception("Direct depth-three disagreement");
    }
    static void CheckPackets() {
        long mod=(long)p*q;
        for(int i=0;i<13;i++){
            int a=1+(31*i+7)%(p-1), k=(i*i*3217+23*i+9)%p;
            int b=k*p+a, s,w; BothCusps(b,out s,out w);
            long direct=0;
            for(int t=0;t<p;t++)direct+=(long)t*ScalarCusp(b+(long)t*q,mod);
            if(w!=Rem(direct,p)||s!=ScalarCusp(b,q))throw new Exception("Packet verification failed at "+b);
        }
        Console.WriteLine("weighted_packets_validated_by_full_child_sum=13");
    }
    static int Main(string[] args) {
        p=int.Parse(args[0]); q=checked(p*p);
        int threads=args.Length>2?int.Parse(args[2]):12;
        int blocks=args.Length>3?int.Parse(args[3]):p;
        if(p<5||p>=30000||p==N||blocks<1||blocks>p)throw new Exception("Unsupported prime or block count");
        string mt=Path.Combine(args[1],"manin_table.json");
        string rw=Path.Combine(args[1],"rows_"+p+".bin");
        string m=Regex.Match(File.ReadAllText(mt),"\"numerators\"\\s*:\\s*\\[([^\\]]+)\\]").Groups[1].Value;
        manin=m.Split(',').Select(int.Parse).ToArray();
        if(manin.Length!=N+1)throw new Exception("Manin table length");
        rows=new ushort[N+1][];
        using(var br=new BinaryReader(File.OpenRead(rw))){
            if(System.Text.Encoding.ASCII.GetString(br.ReadBytes(8))!="BSDROWS1"||br.ReadInt32()!=p||br.ReadInt32()!=N||br.ReadInt32()!=N+1)throw new Exception("Row header");
            for(int i=0;i<=N;i++){
                byte[] bytes=br.ReadBytes(2*(3+2*p)); if(bytes.Length!=2*(3+2*p))throw new EndOfStreamException();
                rows[i]=new ushort[3+2*p];Buffer.BlockCopy(bytes,0,rows[i],0,bytes.Length);
            }
            if(br.BaseStream.Position!=br.BaseStream.Length||!BitConverter.IsLittleEndian)throw new Exception("Row layout");
        }
        Console.WriteLine("p={0} level={1} blocks={2} workers={3} runtime={4} manin_sha256={5} rows_sha256={6}",p,N,blocks,threads,Environment.Version,Hash(mt),Hash(rw));
        inverseN=new int[N];for(int i=1;i<N;i++)inverseN[i]=Inv(i,N);
        inverseP=new int[p]; inverseQ=new int[p];baseLog=new int[p];baseCusp=new int[p];
        bool[] square=new bool[p];for(int a=1;a<p;a++)square[(a*a)%p]=true;
        int ap=0;
        for(int x=0;x<p;x++){int d=Rem(1+4L*x*((long)x*x+x-2),p);if(d!=0)ap+=square[d]?-1:1;}
        int alpha=Rem(ap-(long)p*Inv(Rem(ap,p),p),q);
        if(Rem((long)alpha*alpha-(long)ap*alpha+p,q)!=0)throw new Exception("Hensel check");
        alphaInverse=Inv(alpha,q);a2=Rem((long)alphaInverse*alphaInverse,q);
        a3=Rem((long)a2*alphaInverse,q);half=Inv(2,q);
        for(int i=1;i<p;i++){inverseP[i]=Inv(i,p);inverseQ[i]=Inv(i,q);baseLog[i]=BaseLog(i);baseCusp[i]=ScalarCusp(i,p);}
        Console.WriteLine("ap={0} alpha_mod_p_squared={1} absolute_modulus={2}",ap,alpha,q);
        CheckPackets();
        var timer=Stopwatch.StartNew();
        var terms=new Terms[blocks];
        Parallel.For(0,blocks,new ParallelOptions{MaxDegreeOfParallelism=threads},k=>{terms[k]=Block(k);});
        long b1=0,b2=0,h1=0,h2=0;
        foreach(var t in terms){b1+=t.first;b2+=t.second;h1+=t.weight1;h2+=t.weight2;}
        int r1=Rem(b1+p*h1,q),r2=Rem(b2+p*h2,q), coeff=Rem((long)(r2-r1)*half,q);
        Console.WriteLine("unit_classes={0} elapsed_s={1:F3} base_j={2} base_j_squared={3} correction_j_div_p={4} correction_j_squared_div_p={5}",(long)blocks*(p-1),timer.Elapsed.TotalSeconds,Rem(b1,q),Rem(b2,q),Rem(h1,p),Rem(h2,p));
        Console.WriteLine("moment_j={0} moment_j_squared={1} quadratic_component_period={2} quadratic_full_period={3}",r1,r2,coeff,Rem((long)coeff*half,q));
        if(blocks==p&&p<=101)DirectSmall(r1,r2);
        if(blocks==p&&r1!=0)throw new Exception("Nonzero linear moment");
        return 0;
    }
}
