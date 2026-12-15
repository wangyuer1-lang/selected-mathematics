import java.util.*;

/** Exact cyclic record counts. Each balanced dihedral class is visited once. */
public class Rings {
    static int n,p,mask;
    static int rot(int x,int t){return ((x<<t)|(x>>>(n-t)))&mask;}
    static boolean first(int x) {
        int y=Integer.reverse(x)>>>(32-n);
        for(int t=0;t<n;t++)if(rot(x,t)<x||rot(y,t)<x)return false;
        return true;
    }
    static int range(int x) {
        int lo=0,hi=0,y=0;
        for(int j=0;j<n;j++) {
            y+=2*((x>>j)&1)-1;
            lo=Math.min(lo,y);hi=Math.max(hi,y);
        }
        if(y!=0)throw new AssertionError();
        return hi-lo;
    }
    static String record(int x) {
        // Lengths above half are determined by complementation.
        char[] a=new char[(p+1)*(p+2)/2];
        for(int i=0;i<n;i++) {
            int v=rot(x,i);
            for(int len=1;len<=p;len++)
                a[(len*(len+1)/2)+Integer.bitCount(v&((1<<len)-1))]++;
        }
        return new String(a);
    }
    static int next(int x) {
        int low=x&-x;int v=x+low;
        return v+(((v^x)>>>2)/low);
    }
    static int choose(int n,int k) {
        long a=1;
        for(int j=0;j<k;j++)a=a*(n-j)/(j+1);
        return Math.toIntExact(a);
    }
    static void run(int prime) {
        p=prime;n=p*2;mask=(1<<n)-1;
        int seen=0,classes=0;
        Map<String,Integer> list=new HashMap<>();
        int[] top=new int[p+1], ns=new int[p+1];
        for(int x=(1<<p)-1;x<=mask;x=next(x)) {
            seen++;
            if(!first(x))continue;
            classes++;
            int D=range(x);ns[D]++;
            String s=record(x);
            int code=list.getOrDefault(s,D<<20);
            if((code>>20)!=D||(code&1048575)==1048575)throw new AssertionError();
            list.put(s,++code);
            top[D]=Math.max(top[D],code&1048575);
        }
        if(seen!=choose(n,p))throw new AssertionError("weight layer");
        int B=bits(prime);
        if(top[2]*prime!=B||top[3]*prime>B)throw new AssertionError("short ranges");
        System.out.println(p+" "+seen+" "+classes+" "+list.size()+" "+B+" "+Arrays.toString(Arrays.copyOfRange(top,1,p+1)));
    }
    static int bits(int prime) {
        int z=(1<<prime)-1,best=0;
        Map<String,Integer> f=new HashMap<>();
        for(int i=1;i<=prime/2;i++)for(int x=(1<<i)-1;x<=z;x=next(x)){
            boolean ok=true;
            char[] code=new char[prime/2+1];
            for(int j=0;j<prime;j++){
                int y=((x<<j)|(x>>>(prime-j)))&z;
                if(y<x){ok=false;break;}
                if(2*j<=prime)code[j]=(char)Integer.bitCount(x&y);
            }
            if(ok)best=Math.max(best,f.merge(new String(code),prime,Integer::sum));
        }
        return best;
    }
    public static void main(String[] args){
        for(int p:new int[]{3,5,7,11,13})run(p);
        for(int p:new int[]{17,19,23})System.out.println("B("+p+") = "+bits(p));
    }
}
