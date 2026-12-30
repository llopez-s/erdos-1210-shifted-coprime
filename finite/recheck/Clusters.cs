using System;
using System.IO;
using System.Linq;
using System.Collections.Generic;

// Integer upper bound via a partition into stars of the conflict graph.
// Each center is selected without assuming that it is optimal.
public static class Clusters {
  const long U=10000000000000;
  static long W(int d) => (U-1)/d+1;
  public static void Check(string dir) {
    var rows=File.ReadAllLines(Path.Combine(dir,"small.txt")).Select(l=>int.Parse(l.Split(' ')[0])).ToArray();
    int M=rows.Max();
    var labels=new List<int>[M];
    for(int i=2;i<M;i++) labels[i]=new List<int>();
    for(int i=2;i<M;i++) if(labels[i].Count==0)
      for(int a=i;a<M;a+=i) labels[a].Add(i);
    var fac=new int[M][];
    for(int i=2;i<M;i++) fac[i]=labels[i].ToArray();
    using var file=new StreamWriter(Path.Combine(dir,"star_pending.txt"));
    int count=0,maxN=0;
    long minMargin=long.MaxValue;
    foreach(int n in rows) {
      checked {
        long[] c=new long[n];
        long upper=W(n-1);
        for(int a=2;a<n;a++) {
          if(fac[a].Length==1) c[fac[a][0]]=W(n-a);
          if(fac[a][0]==a) upper-=U/a;
        }
        foreach(long x in c) upper+=x;
        var items=new List<(long,int)>();
        for(int a=2;a<n;a++) if(fac[a].Length>=2) {
          long g=W(n-a);
          foreach(int p in fac[a]) g-=c[p];
          if (g>0) items.Add((g,a));
        }
        items.Sort();
        int[] center=new int[n];
        long[] conflicts=new long[n];
        var leaders=new List<(long,int)>();
        for(int i=items.Count-1;i>=0;i--) {
          var (g,a)=items[i];
          int hit=0;
          foreach(int p in fac[a]) if(center[p]!=0) {hit=p; break;}
          if(hit==0) {
            leaders.Add((g,a));
            foreach(int p in fac[a]) center[p]=a;
          } else {
            // Assign the item only to the star whose center owns hit.
            // If that center is absent at most one item can use hit.
            conflicts[hit]=Math.Max(conflicts[hit],g);
          }
        }
        foreach(var (g,a) in leaders) {
          long other=0;
          foreach(int p in fac[a]) other+=conflicts[p];
          upper+=Math.Max(g,other);
        }
        if(10*upper>=9*U) {
          count++; maxN=n;
          file.WriteLine(n);
        } else minMargin=Math.Min(minMargin,9*U-10*upper);
      }
    }
    Console.WriteLine($"Star bound: {count} remaining, greatest n={maxN}, min rejected 9U-10V={minMargin}");
  }
}
