/*
 * Witnesses for Moser polynomials. Java 17 or later. One CPU thread.
 * Every witness q is a proved prime, tested by trial division.
 * A residue table certifies each polynomial after removal of specified roots.
 */
import java.math.BigInteger;
import java.nio.file.*;
import java.util.*;
import java.security.*;

public class MoserLayers {
    static final int FIRST=4,LAST=1024;
    static final Path IN=Path.of("results/moser_cutoffs.csv"), OUT=Path.of("results/moser_layers.csv");
    static boolean prime(int x){
        if(x<2)return false;
        for(int i=2;i*i<=x;i++)if(x%i==0)return false;
        return true;
    }
    static int[] extraRoots(int s,int k){
        if(s==4&&k==6)return new int[]{12};
        if(s==6&&k==4)return new int[]{8,27};
        if(s==8&&k==6)return new int[]{12};
        if(s==10&&k==6)return new int[]{32};
        if(s==14&&k==5)return new int[]{16,147};
        if(s==21&&k==4)return new int[]{27,98};
        if(s==22&&k==6)return new int[]{32};
        if(s==24&&k==5)return new int[]{27,256};
        if(s==24&&k==9)return new int[]{27};
        if(s==30&&k==6)return new int[]{32};
        if(s==62&&k==7)return new int[]{64};
        if(s==77&&k==4)return new int[]{98,363};
        if(s==126&&k==8)return new int[]{128};
        if(s==133&&k==5)return new int[]{147,1444};
        if(s==1022&&k==11)return new int[]{1024};
        if(s==232&&k==5)return new int[]{256,2523};
        if(s==254&&k==9)return new int[]{256};
        if(s==286&&k==4)return new int[]{363,1352};
        if(s==483&&k==9)return new int[]{486};
        if(s==510&&k==10)return new int[]{512};
        return new int[0];
    }
    static BigInteger F(int s,int n,int k){
        BigInteger a=BigInteger.ZERO,c=BigInteger.ONE;
        for(int i=0;i<s;i++){
            int j=s-i;
            BigInteger w=c.multiply(BigInteger.valueOf(j).pow(k-1));
            a=(j%2==1)?a.add(w):a.subtract(w);
            c=c.multiply(BigInteger.valueOf(n-i)).divide(BigInteger.valueOf(i+1));
        }
        return a;
    }
    static int power(int a,int b,int q){
        long v=1,u=a;
        while(b!=0){
            if((b&1)!=0)v=v*u%q;
            u=u*u%q;b>>=1;
        }
        return (int)v;
    }
    static int mod(int x,int q){
        int t=x%q;return t<0?t+q:t;
    }
    static int norm(int x,int q,long inv){
        // x>=0 and x<2^31. Exact quotient estimate low by at most one.
        int z=x-((int)((x*inv)>>>32))*q-q;
        return z+((z>>31)&q);
    }
    static int rot(int k,int q){
        return (k-1)%(q-1)+1;
    }
    static boolean scan(int s,int k,int q){
        // Independent Pascal differences for one class of k.
        int r=rot(k,q);
        if(r<=s||r<2*s&&(r&1)!=0)return false;
        int[] a=new int[s];
        for(int i=0;i<s;i++){
            int j=s-i,y=power(j,r-1,q);
            a[i]=(j%2==1)?y:q-y;
        }
        for(int i=0;i<q;i++){
            if(a[0]==0)return false;
            for(int j=0;j<s-1;j++){
                int z=a[j]+a[j+1]-q;
                a[j]=z+((z>>31)&q);
            }
        }
        return true;
    }
    static boolean separated(int s,int k,int q,int[] ex){
        for(int i=0;i<ex.length;i++){
            int r=ex[i]%q;
            if(k<=s&&k<=r&&r<=s)return false;
            if(k==1&&r>0&&r<s)return false;
            if(k>=3&&(k&1)!=0&&r==2*s)return false;
            for(int j=0;j<i;j++)if(ex[j]%q==r)return false;
        }
        return true;
    }
    static class Grid{
        int s,q;
        boolean[] clear,shortOK;
        Grid(int order,int prime,boolean low){
            s=order;q=prime;
            if(!(q>2*s&&q<20000))throw new ArithmeticException("prime range");
            long inv=(1L<<32)/q;
            int plus=q*q+q;
            // f and g are the values and formal derivatives of F_{s,k}.
            int[] f=new int[q],g=new int[q];
            clear=new boolean[q];
            shortOK=new boolean[2*s];
            int d=1;
            for(int i=1;i<s;i++)d=d*i%q;
            int scale=power(d,q-2,q);
            for(int i=0;i<q;i++){
                int y=scale,z=0;
                for(int j=1;j<s;j++){
                    if(low)z=norm(q*q+z*(i-j)+y,q,inv);
                    y=norm(q*q+y*(i-j),q,inv);
                }
                f[i]=y;g[i]=z;
            }
            for(int k=1;k<q;k++){
                if(low&&k<2*s){
                    int count=0;
                    boolean simple=true;
                    for(int i=0;i<q;i++)if(f[i]==0){count++;if(g[i]==0)simple=false;}
                    int base=k==1?s-1:Math.max(s-k+1,0)+((k%2==1)?1:0);
                    int[] ex=extraRoots(s,k);
                    shortOK[k]=simple&&count==base+ex.length&&separated(s,k,q,ex);
                    clear[k]=count==0;
                }else{
                    boolean has=false;
                    for(int i=0;i<q;i++)if(f[i]==0){has=true;break;}
                    clear[k]=!has;
                }
                // Recurrence f_{k+1}(X)=(s-X)f_k(X)+X f_k(X-1).
                if(low&&k<2*s-1){
                    int u=f[q-1];
                    for(int i=q-1;i>0;i--){
                        g[i]=norm(plus+(s-i)*g[i]+i*g[i-1]+f[i-1]-f[i],q,inv);
                        f[i]=norm(plus+(s-i)*f[i]+i*f[i-1],q,inv);
                    }
                    g[0]=norm(plus+s*g[0]+u-f[0],q,inv);
                }else{
                    for(int i=q-1;i>0;i--)f[i]=norm(plus+(s-i)*f[i]+i*f[i-1],q,inv);
                }
                f[0]=norm(s*f[0],q,inv);
            }
        }
    }
    static String one(String row)throws Exception{
        String[] a=row.split(",",-1);
        int s=Integer.parseInt(a[0]),limit=Integer.parseInt(a[6]);
        if(s<FIRST||s>LAST||limit<2*s||limit>10000000)throw new ArithmeticException("input");
        ArrayList<BigInteger> extra=new ArrayList<>();
        if(!a[7].isEmpty())for(String b:a[7].split(" "))extra.add(new BigInteger(b));
        int[] hit=new int[limit+1+extra.size()];
        int[] small=new int[2*s-1],big=new int[limit-2*s+1];
        StringBuilder known=new StringBuilder();
        for(int k=1;k<2*s;k++){
            small[k-1]=k;
            for(int n:extraRoots(s,k)){
                if(n<=s||n==2*s||F(s,n,k).signum()!=0)throw new ArithmeticException("bad zero");
                if(known.length()!=0)known.append(" ");
                known.append(n).append("[").append(k).append("]");
            }
        }
        for(int k=2*s;k<=limit;k++)big[k-2*s]=k;
        int A=small.length,B=big.length,C=extra.size(),count=0,grid=0,last=0;
        for(int q=2*s+1;q<20000&&(A+B+C)>0;q+=2){
            if(!prime(q))continue;
            count++;last=q;
            Grid G=null;
            if(A>0||(long)B*s>4L*q){
                G=new Grid(s,q,A>0);
                grid++;
            }
            int x=0;
            for(int i=0;i<A;i++){
                int k=small[i];
                if(G.shortOK[k])hit[k]=q;else small[x++]=k;
            }
            A=x;x=0;
            for(int i=0;i<B;i++){
                int k=big[i];
                if(G!=null?G.clear[rot(k,q)]:scan(s,k,q))hit[k]=q;
                else big[x++]=k;
            }
            B=x;
            for(int i=0;i<extra.size();i++)if(hit[limit+i+1]==0){
                int r=extra.get(i).mod(BigInteger.valueOf(q-1)).intValue();
                if(r==0)r=q-1;
                if(G!=null?G.clear[r]:scan(s,r,q)){hit[limit+i+1]=q;C--;}
            }
            if(count>600)break;
        }
        if(A+B+C!=0)throw new ArithmeticException("s="+s+" unresolved "+A+" "+B+" "+C+
                " low "+Arrays.toString(Arrays.copyOf(small,Math.min(10,A)))+
                " high "+Arrays.toString(Arrays.copyOf(big,Math.min(10,B))));
        MessageDigest hash=MessageDigest.getInstance("SHA-256");
        for(int i=1;i<hit.length;i++){
            if(hit[i]==0)throw new AssertionError();
            hash.update((byte)(hit[i]>>8));hash.update((byte)hit[i]);
        }
        return s+","+(hit.length-1)+","+count+","+grid+","+last+","+known+","+HexFormat.of().formatHex(hash.digest());
    }
    static void audit(){
        for(int s:new int[]{4,6,10,27,77,133,201,232,254,286,392,510,511,512}){
            int q=2*s+1;
            while(!prime(q))q+=2;
            Grid G=new Grid(s,q,true);
            for(int j=0;j<20;j++){
                int k=1+(31+j*821)%(q-1);
                if(G.clear[k]!=scan(s,k,q))throw new AssertionError("cross-check "+s+" "+k);
            }
        }
        System.out.println("PASS independent Pascal checks of the residue recurrence");
    }
    public static void main(String[] args)throws Exception{
        int first=FIRST,last=LAST;
        boolean write=false,demo=false;
        for(String arg:args){
            if(arg.equals("--write"))write=true;
            else if(arg.equals("--demo"))demo=true;
            else if(arg.equals("--audit"))audit();
            else if(arg.startsWith("--first="))first=Integer.parseInt(arg.substring(8));
            else if(arg.startsWith("--last="))last=Integer.parseInt(arg.substring(7));
            else throw new IllegalArgumentException(arg);
        }
        if(write&&(first!=FIRST||last!=LAST||demo))throw new IllegalArgumentException("write full range only");
        if(!(first>=FIRST&&last<=LAST&&first<=last))throw new IllegalArgumentException("bounds");
        List<String> lines=Files.readAllLines(IN);
        if(lines.size()!=LAST-FIRST+2)throw new IllegalArgumentException("missing data");
        List<String> expected=(write||demo)?null:Files.readAllLines(OUT);
        List<String> answers=new ArrayList<>();
        answers.add("s,indices,primes,full_tables,max_prime,additional_roots,sha256_of_first_witnesses");
        long start=System.nanoTime();
        int fail=0;
        for(int s=first;s<=last;s++){
            if(demo&&s!=201&&s!=202&&s!=232&&s!=254&&s!=286&&s!=363&&s!=483&&s!=486&&s!=510&&s!=512&&s!=1022&&s!=1024)continue;
            String line=lines.get(s-FIRST+1);
            if(!line.startsWith(s+","))throw new IllegalArgumentException(line);
            try{
                String got=one(line);
                if(expected!=null&&!got.equals(expected.get(s-FIRST+1)))throw new AssertionError("mismatch "+s);
                answers.add(got);
                if(demo||s%10==0||s==last)System.out.println(got+" elapsed_ms="+(System.nanoTime()-start)/1000000L);
            }catch(ArithmeticException e){System.out.println("FAIL "+e);fail++;}
        }
        if(fail!=0)throw new ArithmeticException("unresolved "+fail);
        if(write)Files.write(OUT,answers);
        System.out.println((write?"WROTE":(demo?"DEMO":"MATCH"))+" orders="+(answers.size()-1));
    }
}
