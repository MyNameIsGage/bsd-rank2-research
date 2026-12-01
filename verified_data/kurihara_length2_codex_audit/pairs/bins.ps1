$ErrorActionPreference = 'Stop'
Add-Type -TypeDefinition @"
using System;
using System.Linq;

public static class CertificateBins {
    static int[] ReadLine() {
        return Console.ReadLine().Split(',').Select(Int32.Parse).ToArray();
    }

    static int[] DiscreteLogs(int p, int g, int q) {
        var log = new int[p];
        int a = 1;
        for (int h = 0; h < p - 1; h++) {
            log[a] = h % q;
            a = (int)((long)a * g % p);
        }
        return log;
    }

    static int Symbol(int a, int n, int[,] edges) {
        int den = 1, prev = 0, x = n, y = a, sum = 0;
        while (y != 0) {
            int b = x / y;
            int next = den * b + prev;
            sum += edges[next % 389, den % 389];
            int rem = x - b*y;
            x = y; y = rem;
            prev = den; den = next;
        }
        return sum;
    }

    public static void Run() {
        int[] args = ReadLine();
        int q = args[0], l = args[1], m = args[2], n = checked(l*m);
        int[] logL = DiscreteLogs(l, args[3], q), logM = DiscreteLogs(m, args[4], q);
        int[] table = ReadLine();
        int[,] edges = new int[389,389];
        for (int i=0; i<389; i++) {
            edges[i,0] = table[389];
            for (int j=1; j<389; j++) edges[i*j % 389,j] = table[i];
        }
        for (int k=0; k<64; k++) {
            int[] ctrl = ReadLine();
            if (Symbol(ctrl[0],n,edges)!=ctrl[1]) throw new Exception("canonical cusp mismatch");
        }
        int[] expectedL = ReadLine(), expectedM = ReadLine();
        long[] marginL = new long[l], marginM = new long[m];
        long[,] bins = new long[q,q];
        long units = 0;
        // A numerator and its negative have equal even symbol and equal logs modulo odd q.
        for (int a=1; a<=(n-1)/2; a++) {
            int i = a%l, j = a%m;
            if (i==0 || j==0) continue;
            int sym = Symbol(a,n,edges);
            bins[logL[i],logM[j]] += 2L*sym;
            marginL[i]+=sym; marginL[l-i]+=sym;
            marginM[j]+=sym; marginM[m-j]+=sym;
            units+=2;
        }
        if (units!=(long)(l-1)*(m-1)) throw new Exception("unit count");
        for (int i=1; i<l; i++) if(marginL[i]!=expectedL[i-1]) throw new Exception("left norm mismatch");
        for (int j=1; j<m; j++) if(marginM[j]!=expectedM[j-1]) throw new Exception("right norm mismatch");
        Console.WriteLine("units "+units);
        for (int i=0; i<q; i++) {
            long[] row = new long[q];
            for (int j=0;j<q;j++) row[j]=bins[i,j];
            Console.WriteLine("bin "+String.Join(",",row));
        }
    }
}
"@
[CertificateBins]::Run()
