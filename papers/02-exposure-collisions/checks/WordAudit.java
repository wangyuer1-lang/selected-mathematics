import java.util.*;
import java.io.*;
import java.nio.file.*;

/**
 * A direct evaluation of the multiset of exposure words. Each summand
 * multiplies one fixed weight per (position, number of earlier neighbours).
 * Overflow gives arithmetic modulo 2^64. No result assumes a collision bound.
 */
public class WordAudit {
    static final int N = 9;
    static int[] adjacency = new int[17];
    static long[] dynamic = new long[1<<16];
    static int[] bits = new int[1<<16];
    static long[][] weight = new long[17][17];

    static void coefficients(long seed) {
        Random rnd = new Random(seed);
        for(int i=1; i<=16; i++)
            for (int j=0; j<i; j++) weight[i][j] = rnd.nextLong();
    }
    static long evaluate(int n) {
        dynamic[0]=1;
        for(int s=1; s<1<<n; s++){
            long val = 0;
            long[] row = weight[bits[s]];
            for(int r=s; r!=0; r&=r-1) {
                int v = Integer.numberOfTrailingZeros(r);
                val += dynamic[s^(1<<v)]*row[Integer.bitCount(s & adjacency[v])];
            }
            dynamic[s]=val;
        }
        return dynamic[(1<<n)-1];
    }
    static void load(int n, long edges) {
        Arrays.fill(adjacency,0);
        int p=0;
        for(int i=1; i<n; i++) for(int j=0; j<i; j++,p++)
            if((edges&(1L<<p))!=0){
                adjacency[i] |= 1<<j;
                adjacency[j] |= 1<<i;
            }
    }
    static long fromFile(Path f) throws IOException {
        Arrays.fill(adjacency,0);
        for(String line:Files.readAllLines(f)){
            String[] ends = line.strip().split("\\s+");
            int i = Integer.parseInt(ends[0]), j = Integer.parseInt(ends[1]);
            if(i<0 || i>15 || j<0 || j>15 || i==j || (adjacency[i]&(1<<j))!=0)
                throw new AssertionError();
            adjacency[i] |= 1<<j;
            adjacency[j] |= 1<<i;
        }
        return evaluate(16);
    }


    // At order ten, choose the half with at most 22 edges. A graph and
    // its complement have 45 edges between them. Exposure words of the
    // complement replace entry j at position i by i-1-j.
    static void ten(Collection<Long> parents) {
        final int l=23, capacity=1<<l, mask=capacity-1;
        long[] seen=new long[capacity];
        boolean zero=false;
        long tests=0,count=0,done=0;
        int[] deg=new int[9];
        for(long parent : parents){
            int e=Long.bitCount(parent);
            if(e>22)continue;
            load(9,parent);
            for(int j=0;j<9;j++)deg[j]=bits[adjacency[j]];
            outer:for(int nb=0;nb<512;nb++) {
                int d=bits[nb];
                if(e+d>22)continue;
                for(int j=0;j<9;j++) if(deg[j]+((nb>>>j)&1)<d)continue outer;
                for(int j=0;j<9;j++)adjacency[j]=(adjacency[j]&511)|(((nb>>>j)&1)<<9);
                adjacency[9]=nb;
                tests++;
                long value=evaluate(10);
                if(value==0) {
                    if(!zero){count++;zero=true;}
                    continue;
                }
                int slot=(int)((value*0x9e3779b97f4a7c15L)>>>(64-l));
                while(seen[slot]!=0 && seen[slot]!=value)slot=(slot+1)&mask;
                if(seen[slot]==0){seen[slot]=value;count++;}
                if(count>capacity*9L/10)throw new IllegalStateException("increase table");
            }
            done++;
            if(done%25000==0)System.err.println("parents "+done+" tests "+tests+" found "+count);
        }
        System.out.println("HALF 10 "+tests+" "+count);
    }

    public static void main(String[] args) throws IOException {
        for (int s=0; s<bits.length; s++) bits[s]=Integer.bitCount(s);
        coefficients(2390117L);
        Collection<Long> level = List.of(0L);
        for(int n=1; n<=N; n++) {
            HashMap<Long,Long> next = new HashMap<>();
            int pos = (n-1)*(n-2)/2;
            long tests = 0;
            for(long parent : level) {
                load(n-1,parent);
                int[] deg = new int[n-1];
                for(int j=0; j<n-1; j++) deg[j] = bits[adjacency[j]];
                outer:
                for(int nb=0; nb<(1<<(n-1)); nb++) {
                    int d=bits[nb];
                    for(int j=0; j<n-1; j++)
                        if(deg[j]+((nb>>>j)&1)<d) continue outer;
                    tests++;
                    long q=parent | ((long)nb<<pos);
                    load(n,q);
                    long z=evaluate(n);
                    next.putIfAbsent(z,q);
                }
            }
            level=next.values();
            System.out.println("ROW "+n+" "+tests+" "+next.size());
        }
        if(args.length>2 && args[2].equals("--ten"))ten(level);
        for(int rep=0; rep<16; rep++) {
            coefficients(10035337L*rep+34981L);
            long v=fromFile(Paths.get(args[0])),w=fromFile(Paths.get(args[1]));
            if(v!=w)throw new AssertionError("different values");
            System.out.println("PAIR "+rep+" "+Long.toUnsignedString(v));
        }
    }
}
