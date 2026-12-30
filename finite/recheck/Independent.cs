using System;
using System.IO;
using System.Numerics;
using System.Collections.Generic;

// Independent computation for the finite check on problem 1210.
// For n<=10^6 use direct sums for small labels and count + first moment
// of primes in disjoint intervals for the remaining labels. No window
// differences, modular accumulators, output from scan, or trace files.
// For the four larger n compute individual sums using a fresh odd sieve.
public static class Independent {
  const long S=1L<<59;
  const int N=1000000;
  static int width(int t) => 1 << Math.Max(0,BitOperations.Log2((uint)t)-3);
  static long endpoint(int t) {
    checked {
      int w=width(t);
      long den=(long)t*w;
      return ((S+den-1)/den)*w;
    }
  }
  static long F(int d) {
    checked {
      int w=width(d), t=d/w*w;
      long h=endpoint(t);
      long delta=endpoint(t+w)-h;
      if (delta%w!=0) throw new Exception("inexact chord");
      long v=h+(delta/w)*(d-t);
      if ((Int128)v*d<S) throw new Exception("lower chord");
      return v;
    }
  }
  static int[] primes(int m) {
    var ps=new List<int>();
    for (int i=2;i<=m;i++) {
      bool prime=true;
      foreach (int p in ps) {
        if(p*p>i) break;
        if(i%p==0) {prime=false; break;}
      }
      if(prime) ps.Add(i);
    }
    return ps.ToArray();
  }
  public static void Prefix(string output) {
    checked {
      int[] lpf=new int[N+1], last=new int[1001];
      long[] weight=new long[N+1], positions=new long[N+1];
      int[] count=new int[N+1];
      var ps=primes(1000);
      var pieces=new List<(int left,int right,long ht,long slope)>();
      for(int d=1;d<N;d+=width(d)) {
        int w=width(d);
        pieces.Add((d,d+w-1,F(d),(F(d+w)-F(d))/w));
      }
      // Euler linear sieve, with each composite produced exactly once.
      List<int> all=new List<int>();
      for(int i=2;i<N;i++) {
        if (lpf[i]==0) {lpf[i]=i; all.Add(i);}
        foreach(int p in all) {
          if(p>lpf[i] || (long)p*i>=N) break;
          lpf[p*i]=p;
        }
      }
      for(int i=1;i<=N;i++) {
        weight[i]=F(i);
        bool large=i>1000 && i==lpf[i];
        count[i]=count[i-1]+(large?1:0);
        positions[i]=positions[i-1]+(large?i:0);
      }
      long baseline=0, peak=0, totalN=0;
      int next=10, best=0, alerts=0, high=0;
      using var stream=new StreamWriter(Path.Combine(output,"small.txt"));
      using var flags=new StreamWriter(Path.Combine(output,"flags_rebuilt.txt"));
      for(int n=2;n<=N;n++) {
        int i=n-1;
        if(i>1 && i==lpf[i]) baseline+=S/i;
        if(lpf[i]<=1000) last[lpf[i]]=i;
        long q=weight[i];
        foreach(int p in ps) {
          if(p>=n) break;
          q+=weight[n-last[p]];
        }
        foreach(var k in pieces) {
          int a=n-k.left;
          if(a<=1000) break;
          int b=Math.Max(1000,n-k.right-1);
          long how=count[a]-count[b];
          long offset=how*a-positions[a]+positions[b];
          if (offset<0 || offset>how*(k.right-k.left)) throw new Exception("moment");
          q+=how*k.ht+offset*k.slope;
        }
        long u=q-baseline;
        if(n==next) {
          Console.WriteLine($"Prefix first max at {best} numerator {peak}");
          next*=10;
          peak=0;
        }
        if(n>=7) {
          if(u>peak) {peak=u; best=n;}
          if(u*10>=9*S) {stream.WriteLine($"{n} {q} {baseline}"); alerts++; totalN+=n;}
          if(u>=S/10000*9694) {flags.WriteLine($"{n} {q} {baseline}"); high++;}
        }
      }
      Console.WriteLine($"rows={N-1}, alerts={alerts}, total n={totalN}, flags={high}");
    }
  }

  // At n, the largest multiple of p having least factor p is p times
  // the largest m <= (n-1)/p with no prime factor smaller than p.
  static int directLast(int n, int p, int[] ps) {
    for(int m=(n-1)/p;m>=p;m--) {
      bool good=true;
      foreach(int r in ps) {
        if(r>=p || r*r>m) break;
        if(m%r==0) {good=false; break;}
      }
      if(good) return m*p;
    }
    throw new Exception("factor");
  }
  public static void Large() {
    checked {
      int[] targets={1045580,10550810,122206970,1000000000};
      var ps=primes(31622);
      long[] sum=new long[4], baseP=new long[4];
      for(int j=0;j<4;j++) {
        int n=targets[j];
        sum[j]=F(n-1)+F(n-directLast(n,2,ps));
        baseP[j]=S/2;
      }
      int np=1;
      const int length=1<<16;
      var composite=new bool[length];
      for(int L=3;L<targets[3];L+=2*length) {
        int R=Math.Min(targets[3]-1,L+2*length-2);
        Array.Clear(composite);
        foreach(int p in ps) {
          if(p==2) continue;
          if(p*p>R) break;
          int m=Math.Max(p,(L+p-1)/p);
          if(m%2==0) m++;
          for(int i=(m*p-L)/2;i<length;i+=p) composite[i]=true;
        }
        for (int p=L;p<=R;p+=2) {
          if(composite[(p-L)/2]) continue;
          np++;
          long price=S/p;
          for(int j=3;j>=0 && targets[j]>p;j--) {
            int n=targets[j];
            int a=(long)p*p<n?directLast(n,p,ps):p;
            sum[j]+=F(n-a);
            baseP[j]+=price;
          }
        }
      }
      long[] expected = {505632952267996438L,486211578806151660L,470028843562866776L,318813239268209764L};
      if (np!=50847534) throw new Exception("prime count");
      for(int j=0;j<4;j++) if(sum[j]-baseP[j]!=expected[j]) throw new Exception("large sample");
      Console.WriteLine($"Primes below 10^9: {np}");
      for(int j=0;j<4;j++) Console.WriteLine($"Direct n={targets[j]} Q={sum[j]} P={baseP[j]} numerator={sum[j]-baseP[j]}");
    }
  }
}
