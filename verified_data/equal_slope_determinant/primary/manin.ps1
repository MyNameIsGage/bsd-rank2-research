$ErrorActionPreference = 'Stop'
Add-Type -TypeDefinition @"
using System;
using System.Linq;
public static class MixedManin {
    static int[] Numbers() {
        return Console.ReadLine().Split(',').Select(Int32.Parse).ToArray();
    }
    static int[] Logs(int l, int g, int q) {
        int[] v = new int[l];
        int a = 1;
        for (int j=0;j<l-1;j++) {
            v[a]=j%q;
            a=(int)((long)a*g%l);
        }
        return v;
    }
    public static void Run() {
        int[] symbols=Numbers();
        int[,] edges=new int[389,389];
        for (int d=0;d<389;d++) {
            edges[d,0]=symbols[389];
            for (int e=1;e<389;e++) edges[d*e%389,e]=symbols[d];
        }
        int[] config=Numbers();
        
        for(int i=0;i<config[1];i++) {
            int[] data=Numbers();
            int l=data[0], t=data[1], q=data[4];
            int n=checked(l*t);
            int[] llog=Logs(l,data[2],q),tlog=Logs(t,data[3],q);
            long total=0;
            // Both log factors and the plus symbol are unchanged by a -> n-a.
            for(int a=1;a<=(n-1)/2;a++) {
                int w=llog[a%l]*tlog[a%t];
                if(w==0) continue;
                int x=n,y=a,prev=0,den=1,s=0;
                while(y!=0) {
                    int b=x/y, rem=x-b*y;
                    int next=prev+b*den;
                    s+=edges[next%389,den%389];
                    prev=den; den=next; x=y; y=rem;
                }
                total+=2L*w*s;
            }
            Console.WriteLine("pair ["+l+", "+t+", "+total+", "+((total%q+q)%q)+"]");
        }
    }
}
"@
[MixedManin]::Run()
