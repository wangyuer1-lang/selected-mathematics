/*
 * Enumeration kernel for the accompanying proof about Moser recovery.
 * Run via python -B checks/moser.py. Java 17+, no dependencies, one thread.
 * Counts, hashes and the algebraic rank test have different roles.
 * Equal records must have equal hashes. We return all hash collisions to
 * Python, which groups and checks the complete integer vectors independently.
 */
import java.util.*;
import java.io.*;

public class ResidueDeck {
    static final int Q=65537;
    static int[] inv=new int[Q];
    static {
        inv[1]=1;
        for(int i=2;i<Q;i++) inv[i]=(int)(Q-(long)(Q/i)*inv[Q%i]%Q);
        for(int i=1;i<Q;i++) if((long)i*inv[i]%Q!=1) throw new AssertionError();
    }
    static int mod(long x) {int t=(int)(x%Q); return t<0?t+Q:t;}
    static int[][] coef=new int[7][11];
    static {
        for(int j=1;j<=10;j++) {
            int a=(j%2==0)?-1:1;
            for(int k=1;k<=6;k++) {coef[k][j]=a; a*=j;}
        }
    }
    static int[] pivot=new int[32];
    static int[][] col=new int[32][32];
    static boolean dependent(int n,int d) {
        Arrays.fill(pivot,-1);
        outer: for(int y=0;y<n;y++){
            int[] a=col[y];
            for(int i=0;i<d;i++) if(a[i]!=0){
                if(pivot[i]<0){
                    pivot[i]=y;
                    int v=inv[a[i]];
                    for(int j=i+1;j<d;j++) a[j]=mod((long)a[j]*v);
                    continue outer;
                }
                int[] b=col[pivot[i]];
                for(int j=i+1;j<d;j++) a[j]=mod(a[j]-(long)a[i]*b[j]);
            }
            return true;
        }
        return false;
    }
    static int[][] direct=new int[11][32];
    static void record(int[] input,int d,int s) {
        for(int[] r:direct) Arrays.fill(r,0);
        direct[0][0]=1;
        for(int i=0;i<d;i++) for(int l=0;l<input[i];l++)
            for(int h=s;h>=1;h--)
                for(int j=0;j<d;j++) direct[h][(i+j)%d]+=direct[h-1][j];
    }
    static int entry(int d,int s,int k,int r,int i) {
        long z=0;
        for(int j=1;j<=s;j++) z+=(long)coef[k][j]*direct[s-j][(r+j*(d-i))%d];
        return mod(z);
    }
    static boolean plainTest(int[] input,int d,int s,int k) {
        int t=0;
        for(int i=0;i<d;i++) if(input[i]>=k) {
            for(int r=0;r<d;r++) col[t][r]=entry(d,s,k,r,i);
            t++;
        }
        return dependent(t,d);
    }
    static String encode(int[] a,int d) {
        StringBuilder z=new StringBuilder();
        for(int i=0;i<d;i++) z.append((char)(65+a[i]));
        return z.toString();
    }
    static int[] decode(String word) {return word.chars().map(z->z-65).toArray();}

    // In a split from m to 2m, use both X^m=1 and X^m=-1.
    // The restriction to the first gives the parent matrix on column sums.
    static int m, high;
    static boolean plain;
    static int[] u=new int[32], c;
    static int[][][] parent=new int[5][16][16];
    static class Kernel {
        int n=0;
        int[][] B;
        Kernel(int k,int mask) {
            int[] p=new int[m];
            Arrays.fill(p,-1);
            int[][] z=new int[m][m];
            for(int i=0;i<m;i++) System.arraycopy(parent[k][i],0,z[i],0,m);
            int t=0;
            for(int h=0;h<m;h++) if((mask&(1<<h))!=0){
                int l=t;
                while(l<m && z[l][h]==0) l++;
                if(l==m) continue;
                int[] tmp=z[t]; z[t]=z[l]; z[l]=tmp;
                int v=inv[z[t][h]];
                for(int j=0;j<m;j++) z[t][j]=mod((long)v*z[t][j]);
                for(int i=0;i<m;i++) if(i!=t && z[i][h]!=0){
                    v=z[i][h];
                    for(int j=0;j<m;j++) z[i][j]=mod(z[i][j]-(long)v*z[t][j]);
                }
                p[h]=t++;
            }
            B=new int[Integer.bitCount(mask)-t][m];
            for(int h=0;h<m;h++) if((mask&(1<<h))!=0 && p[h]<0){
                B[n][h]=1;
                for(int j=0;j<m;j++) if(p[j]>=0) B[n][j]=mod(-z[p[j]][h]);
                n++;
            }
        }
    }
    static Kernel[][] bases;
    static int[][][] partial=new int[17][7][16];
    // A null vector projects to a parent null vector. Pick a lift into
    // a permitted child. The rest is spanned by differences of siblings.
    static boolean foldedTest(int k) {
        int mask=0,both=0,negative=0;
        for(int i=0;i<m;i++){
            if(u[i]>=k) {
                mask|=1<<i;
                if(u[i+m]>=k) both|=1<<i;
            } else if(u[i+m]>=k) {mask|=1<<i;negative|=1<<i;}
        }
        Kernel T=bases[k][mask];
        if(T==null) T=bases[k][mask]=new Kernel(k,mask);
        int n=T.n+Integer.bitCount(both);
        if(n==0) return false;
        if(n>m) return true;
        int[][] F=partial[m];
        for(int h=0;h<T.n;h++) Arrays.fill(col[h],0);
        int d=T.n;
        for(int x=mask;x!=0;x&=x-1){
            int i=Integer.numberOfTrailingZeros(x);
            boolean db=(both&(1<<i))!=0;
            boolean need=false;
            for(int h=0;h<T.n && !need;h++) need=T.B[h][i]!=0;
            if(!need && !db) continue;
            int sign=(negative&(1<<i))!=0?-1:1;
            for(int l=0;l<m;l++){
                int a=0,b=0;
                for(int j=1;j<=5;j+=2){
                    int y=(l-j*i)&(2*m-1);
                    a+=coef[k][j]*(y<m?F[6-j][y]:-F[6-j][y-m]);
                }
                if(db) col[d][l]=mod(a); // half the sibling difference
                if(!need) continue;
                for(int j=2;j<=6;j+=2){
                    int y=(l-j*i)&(2*m-1);
                    b+=coef[k][j]*(y<m?F[6-j][y]:-F[6-j][y-m]);
                }
                int y=sign*a+b;
                for(int h=0;h<T.n;h++) if(T.B[h][i]!=0)
                    col[h][l]=mod(col[h][l]+(long)T.B[h][i]*y);
            }
            if(db) d++;
        }
        if(d!=n) throw new AssertionError();
        return dependent(n,m);
    }
    static long steps;
    static long[] keys,values;
    static int bits;
    static int[] stabilizer;
    static long pack() {
        long s=0; int j=0;
        for(int i=0;i<2*m;i++) {j+=u[i]; s|=1L<<(j++);}
        if(j>63) throw new AssertionError();
        return s;
    }
    static String unpack(long s) {
        StringBuilder z=new StringBuilder();
        for(int i=0;i<2*m;i++){
            int j=Long.numberOfTrailingZeros(s);
            z.append((char)(65+j)); s>>>=j+1;
        }
        return z.toString();
    }
    static boolean second;
    static void take() {
        steps++;
        if(plain) record(u,2*m,6);
        long z=0;
        for(int i=0;i<m;i++){
            int v=plain?direct[6][i]-direct[6][i+m]:partial[m][6][i];
            z=z*123456791L+v+13; // overflow intentionally defines a hash
        }
        if(z==0) z=1;
        int i=(int)((z^(z>>>33))*0x9e3779b97f4a7c15L>>>(64-bits));
        while(keys[i]!=0 && keys[i]!=z) i=(i+1)&(keys.length-1);
        if(keys[i]==z) System.out.println("D "+unpack(values[i])+" "+encode(u,2*m));
        else if(!second) {keys[i]=z; values[i]=pack();}
        if(high==0) return;
        // For the equal-input-histogram rank test only, one orbit representative suffices.
        for(int a:stabilizer) for(int j=1;j<2*m;j++){
            int v=u[(j*a)%(2*m)];
            if(u[j]>v) return;
            if(u[j]<v) break;
        }
        for(int k=1;k<=high;k++){
            if(plain?plainTest(u,2*m,6,k):foldedTest(k)){
                System.out.println("S "+encode(u,2*m));
                break;
            }
        }
    }
    static int[][][] coeff=new int[28][28][7];
    static int binom(int n,int k) {
        int z=1;
        for(int i=1;i<=k;i++) z=z*(n-i+1)/i;
        return z;
    }
    static {
        for(int i=0;i<=27;i++) for(int j=0;j<=i;j++)
            for(int h=0;h<=6;h++) for(int l=0;l<=h;l++)
                coeff[i][j][h]+=(l%2==0?1:-1)*binom(j,l)*binom(i-j,h-l);
        partial[0][0][0]=1;
    }
    static void lift(int r,int total) {
        if(r==m) {take(); return;}
        int[][] a=partial[r],b=partial[r+1];
        int step=r==m-1?2:1;
        for(int k=step==2?(total&1):0;k<=c[r];k+=step){
            u[r]=c[r]-k; u[r+m]=k;
            if(!plain){
                for(int i=0;i<=6;i++) System.arraycopy(a[i],0,b[i],0,m);
                for(int h=1;h<=Math.min(c[r],6);h++){
                    int d=coeff[c[r]][k][h];
                    if(d==0) continue;
                    int y=(h*r)&(2*m-1);
                    if(y>=m) {d=-d; y-=m;}
                    for(int j=h;j<=6;j++){
                        int[] to=b[j],fr=a[j-h];
                        int i=0;
                        for(;i<m-y;i++) to[i+y]+=fr[i]*d;
                        for(;i<m;i++) to[i+y-m]-=fr[i]*d;
                    }
                }
            }
            lift(r+1,total+k);
        }
    }
    static void runDyadic(String[] row) {
        high=Integer.parseInt(row[0]);
        m=row[1].length();
        if(m<2 || m>16 || Integer.bitCount(m)!=1) throw new AssertionError();
        if((high==0)!=(row.length==3)) throw new AssertionError();
        for(int t=1;t<row.length;t++){
            c=decode(row[t]); second=(t==2);
            if(c.length!=m || Arrays.stream(c).sum()!=27) throw new AssertionError();
            int total=0; long number=1;
            for(int i=0;i<m;i++){total+=c[i]*i; number*=1+c[i];}
            if(total%m!=0) throw new AssertionError();
            if(!second){
                bits=2;
                while((1L<<bits)<number) bits++;
                if(bits>23) throw new AssertionError();
                if(keys==null || keys.length<(1<<bits)){
                    keys=new long[1<<bits]; values=new long[1<<bits];
                }
                // Use the entire allocated table for the bucket set.
                bits=Integer.numberOfTrailingZeros(keys.length);
                Arrays.fill(keys,0);
            }
            if(high>0){
                ArrayList<Integer> sym=new ArrayList<>();
                for(int a=3;a<2*m;a+=2){
                    boolean fixes=true;
                    for(int i=0;i<m;i++) if(c[(i*a)%m]!=c[i]) fixes=false;
                    if(fixes) sym.add(a);
                }
                stabilizer=sym.stream().mapToInt(x->x).toArray();
                if(!plain){
                    record(c,m,6);
                    for(int k=1;k<=high;k++) for(int i=0;i<m;i++)
                        for(int j=0;j<m;j++) parent[k][i][j]=entry(m,6,k,i,j);
                    bases=new Kernel[high+1][1<<m];
                }
            }
            long old=steps;
            lift(0,total/m);
            if(2*(steps-old)!=number) throw new AssertionError();
        }
    }


    // A second way of producing E_j and testing ranks for the ten-sum run.
    // The Newton identities are used over the integers before reducing any columns.
    static long[] Etemp=new long[32];
    static void tenRecord(int[] input,int d,int s){
        if(!plain) {record(input,d,s); return;}
        for(int[] z:direct) Arrays.fill(z,0);
        direct[0][0]=1;
        for(int h=1;h<=s;h++){
            Arrays.fill(Etemp,0);
            for(int j=1;j<=h;j++) for(int i=0;i<d;i++) if(input[i]>0){
                int off=j*i%d,weight=j%2==0?-input[i]:input[i];
                int[] a=direct[h-j];
                for(int t=0;t<d-off;t++)Etemp[off+t]+=(long)weight*a[t];
                for(int t=d-off;t<d;t++)Etemp[off+t-d]+=(long)weight*a[t];
            }
            for(int t=0;t<d;t++){
                if(Etemp[t]<0 || Etemp[t]%h!=0)throw new AssertionError();
                direct[h][t]=Math.toIntExact(Etemp[t]/h);
            }
        }
    }
    static boolean tenTest(int[] input,int d,int s,int k){
        if(!plain) return plainTest(input,d,s,k);
        int t=0;
        for(int i=0;i<d;i++)if(input[i]>=k){
            Arrays.fill(Etemp,0);
            for(int j=1;j<=s;j++){
                int off=j*i%d;
                long weight=j%2==0?-1:1;
                for(int h=1;h<k;h++)weight*=j;
                for(int l=0;l<d-off;l++)Etemp[off+l]+=weight*direct[s-j][l];
                for(int l=d-off;l<d;l++)Etemp[off+l-d]+=weight*direct[s-j][l];
            }
            for(int l=0;l<d;l++)col[t][l]=mod(Etemp[l]);
            t++;
        }
        // Eliminate bottom to top without using inverses.
        int j=t;
        for(int l=d-1;l>=0 && j>0;l--){
            int a=j-1;
            while(a>=0 && col[a][l]==0) a--;
            if(a<0) continue;
            int[] b=col[a];
            col[a]=col[--j];
            col[j]=b;
            for(int h=0;h<j;h++){
                int[] u=col[h];
                if(u[l]==0) continue;
                for(int r=0;r<l;r++) u[r]=mod((long)b[l]*u[r]-(long)u[l]*b[r]);
            }
        }
        return j>0;
    }

    // All centered histograms on seven residues. Hash collisions are returned
    // for every pair of unequal inputs, before any orbit or rank filter.
    static int[] c7=new int[7];
    static HashMap<Long,String> h7=new HashMap<>();
    static long reps;
    static void r7(int t,int rem,int weight){
        if(t<6){
            for(int j=0;j<=rem;j++){
                c7[t]=j;
                r7(t+1,rem-j,weight+t*j);
            }
            return;
        }
        c7[6]=rem;
        if((weight+6*rem)%7!=0)return;
        steps++;
        tenRecord(c7,7,10);
        long f=0;
        for(int l=0;l<7;l++)f=123456791L*f+direct[10][l];
        String st=encode(c7,7);
        String old=h7.putIfAbsent(f,st);
        if(old!=null)System.out.println("D "+old+" "+st);
        for(int a=2;a<7;a++) for(int i=1;i<7;i++){
            int u=c7[i*a%7];
            if(u<c7[i])return;
            if(u>c7[i])break;
        }
        reps++;
        for(int k=1;k<=6;k++) if(tenTest(c7,7,10,k)){
            System.out.println("S "+st);
            break;
        }
    }


    // All joint histograms with the two fixed margins in C3 and C5.
    static int[] c15=new int[15], row3={12,7,13},col5={6,6,7,7,6};
    static HashMap<Long,String> h15=new HashMap<>();
    static void r15(int t){
        int x=t,y=t+5,z=t+10;
        for(int i=0;i<=Math.min(row3[x%3],col5[t]);i++){
            for(int j=0;j<=Math.min(row3[y%3],col5[t]-i);j++){
                int k=col5[t]-i-j;
                if(k>row3[z%3])continue;
                c15[x]=i; c15[y]=j; c15[z]=k;
                row3[x%3]-=i; row3[y%3]-=j; row3[z%3]-=k;
                if(t==4){
                    steps++;
                    tenRecord(c15,15,10);
                    long f=0;
                    for(int l=0;l<15;l++)f=123456791L*f+direct[10][l];
                    String st=encode(c15,15);
                    String old=h15.putIfAbsent(f,st);
                    if(old!=null)System.out.println("D "+old+" "+st);
                    if(tenTest(c15,15,10,1))System.out.println("S "+st);
                }else r15(t+1);
                row3[x%3]+=i; row3[y%3]+=j; row3[z%3]+=k;
            }
        }
    }


    // At length 32, s=10, enumerate the C_21 histograms above (8,4,...,4).
    // Noncoincident histograms have a single possible displacement, established
    // separately by the C_3 six-moment test. The first index there is residue 0.
    static int[] x21=new int[21], y21=new int[21], h3=new int[3];
    static int[] units21={2,4,5,8,10,11,13,16,17,19,20};
    static long extra;
    static boolean orbit21(){
        for(int a:units21) for(int i=1;i<21;i++){
            int t=x21[a*i%21];
            if(t<x21[i])return false;
            if(t>x21[i])break;
        }
        return true;
    }
    static void step21(int r,int w) {
        if(r<7){
            int n=r==0?8:4;
            for(int i=0;i<=n;i++) for(int j=0;j<=n-i;j++){
                x21[r]=i;x21[r+7]=j;x21[r+14]=n-i-j;
                step21(r+1,w+i*r+j*(r+7)+(n-i-j)*(r+14));
            }
            return;
        }
        if(w%3!=0||!orbit21()) return;
        for(int i=0;i<3;i++){
            h3[i]=x21[i]+x21[i+3]+x21[i+6]+x21[i+9]+x21[i+12]+x21[i+15]+x21[i+18];
            if(h3[i]<6)return;
        }
        steps++;
        tenRecord(x21,21,10);
        for(int k=1;k<=3;k++)if(tenTest(x21,21,10,k)){
            System.out.println("S "+encode(x21,21));
            break;
        }
        if(x21[0]>=6 && ((h3[0]==8 && Math.min(h3[1],h3[2])==9) ||
                         (h3[0]==12 && Math.min(h3[1],h3[2])==7))){
            extra++;
            int[] row=direct[10].clone();
            System.arraycopy(x21,0,y21,0,21);
            y21[0]-=6;
            for(int i=3;i<21;i+=3)y21[i]++;
            tenRecord(y21,21,10);
            if(Arrays.equals(row,direct[10]))System.out.println("D "+encode(x21,21)+" "+encode(y21,21));
        }
    }

    public static void main(String[] args) throws Exception {
        plain=args.length>1 && args[1].equals("plain");
        if(args[0].equals("ten7")){
            r7(0,32,0);
            System.out.println("N "+steps+" "+reps);
            return;
        }
        if(args[0].equals("ten15")){
            r15(0);
            System.out.println("N "+steps);
            return;
        }
        if(args[0].equals("ten21")){
            step21(0,0);
            System.out.println("N "+steps+" "+extra);
            return;
        }
        BufferedReader in=new BufferedReader(new InputStreamReader(System.in));
        for(String line;(line=in.readLine())!=null;){
            if(line.isBlank()) continue;
            String[] row=line.trim().split(" ");
            if(args[0].equals("double")) runDyadic(row);
            else throw new IllegalArgumentException();
        }
        System.out.println("N "+steps);
    }
}
