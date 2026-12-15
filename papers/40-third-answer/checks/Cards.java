import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Verify the printed certificate, then store its images under
 * permuting and complementing columns and relabelling the three tables.
 * Sorting row multisets and sorting the three codes do the latter exactly.
 */
public final class Cards {
    record Key(long a, long b, long c) {}
    static Key sorted(long a,long b,long c) {
        if (a>b) {long t=a; a=b; b=t;}
        if (b>c) {long t=b; b=c; c=t;}
        if (a>b) {long t=a; a=b; b=t;}
        return new Key(a,b,c);
    }
    static final Set<Key> good = new HashSet<>();
    static int[] decode(String s) {
        int[] p=s.chars().map(c->Character.digit(c,32)).toArray();
        for(int v:p) if(v<0)throw new AssertionError("digit");
        return p;
    }
    static long code(int[] r) {
        Arrays.sort(r);
        long w=1;                       // length is retained
        for(int x:r)w=(w<<5)|x;
        return w;
    }
    static void close(int[] old,int used,int depth,int[][] rows) {
        if(depth<5) {
            for(int i=0;i<5;i++)if((used&(1<<i))==0) {
                old[depth]=i;
                close(old,used|(1<<i),depth+1,rows);
            }
            return;
        }
        int[] map=new int[32];
        for(int x=0;x<32;x++)for(int i=0;i<5;i++)map[x]|=((x>>old[i])&1)<<i;
        for(int f=0;f<32;f++) {
            long[] z=new long[3];
            for(int j=0;j<3;j++) {
                int[] a=rows[j].clone();
                for(int l=0;l<a.length;l++) a[l]=map[a[l]]^f;
                z[j]=code(a);
            }
            good.add(sorted(z[0],z[1],z[2]));
        }
    }
    static int walsh(String s,int a,int j) {
        int sum=0;
        for(int x=0;x<32;x++)if(s.charAt(x)-'0'==j)
            sum+=((Integer.bitCount(x&a)&1)==0)?1:-1;
        return sum;
    }
    static void load() throws IOException {
        var colors=Files.readAllLines(Path.of("colors.txt"));
        var cards=Files.readAllLines(Path.of("cards.txt"));
        if(colors.size()!=7||cards.size()!=27)throw new AssertionError("input");
        for(String s:colors) {
            if(!s.matches("[012]{32} [012]{32}"))throw new AssertionError("colors");
            String[] pair=s.split(" ");
            for(int i=0;i<3;i++)for(int x=0;x<32;x++) {
                int u=walsh(pair[0],x,i),v=walsh(pair[1],x,i);
                if((x==31&&u!=0)||(Integer.bitCount(x)>=4&&u!=v))
                    throw new AssertionError("degree");
            }
        }
        for(String line:cards) {
            String[] fields=line.split(" ");
            String[] c=colors.get(Integer.parseInt(fields[0])).split(" ");
            int[][] t=new int[3][];
            int score=0;
            for(int j=0;j<3;j++) {
                t[j]=decode(fields[j+1]);
                if(t[j].length!=t[0].length||t[j].length>8)throw new AssertionError("length");
                for(int x:t[j]) {
                    if(c[1].charAt(x)-'0'==j)score+=2;
                    if(c[0].charAt(x)-'0'==j)score--;
                }
            }
            if(score<36||score!=Integer.parseInt(fields[4]))throw new AssertionError("score");
            close(new int[5],0,0,t);
        }
        System.out.println("7 color pairs, 27 cards, "+good.size()+" distinct signed images");
    }
    record View(long word,int support) {
        static View project(int[] rows,int coords) {
            int[] x=new int[rows.length];int supp=0;
            for(int j=0;j<x.length;j++) {
                int k=0;
                for(int u=coords;u!=0;u&=u-1) {
                    if((rows[j]&(u&-u))!=0)x[j]|=1<<k;
                    k++;
                }
                supp|=1<<x[j];
            }
            return new View(code(x),supp);
        }
    }
    static boolean covers(View a, View b, View c) {
        long x=a.word, y=b.word, z=c.word;
        if((a.support&b.support&c.support)!=0) {
            // Remove the same multiset from all lists. Each removal costs +1
            // in the original score. A false negative can only abort the run.
            long[] r={x,y,z},p={1,1,1};
            while(r[0]>1||r[1]>1||r[2]>1) {
                int m=-1;
                for(int j=0;j<3;j++)if(r[j]>1)m=Math.max(m,(int)(r[j]&31));
                boolean all=true;
                for(int j=0;j<3;j++)if(r[j]<=1||(r[j]&31)!=m)all=false;
                for(int j=0;j<3;j++)if(r[j]>1&&(r[j]&31)==m) {
                    if(!all)p[j]=(p[j]<<5)|m;
                    r[j]>>>=5;
                }
            }
            for(int j=0;j<3;j++) {
                long q=1;
                while(p[j]>1) {q=(q<<5)|(p[j]&31);p[j]>>>=5;}
                r[j]=q;
            }
            x=r[0]; y=r[1]; z=r[2];
        }
        return good.contains(sorted(x,y,z));
    }
    static final class Images {
        final List<View[]> maps=new ArrayList<>();
        Images(int h,int[][] rows) {
            for(int u=0;u<1<<h;u++)if(Integer.bitCount(u)==5) {
                View[] a=new View[rows.length];
                for(int i=0;i<a.length;i++)if(rows[i]!=null)a[i]=View.project(rows[i],u);
                maps.add(a);
            }
        }
        void test(int i,int j,int k) {
            for(View[] a:maps)if(covers(a[i],a[j],a[k]))return;
            throw new AssertionError("uncovered triple");
        }
    }
}
