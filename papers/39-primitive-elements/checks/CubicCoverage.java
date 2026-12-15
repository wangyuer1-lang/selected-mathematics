/*
 * Projective enumeration for primitive cubics. This program consumes
 * the seeds verified by all_cubics.py. Invoke it via that script.
 * The wrapper places the source and the two CSV files in a temporary directory.
 */
import java.nio.file.*;
import java.util.*;

public final class CubicCoverage {
    static void require(boolean ok){if(!ok)throw new IllegalStateException();}
    static long[] primes(String s){
        return s.isEmpty()?new long[0]:Arrays.stream(s.split(" ")).mapToLong(Long::parseLong).toArray();
    }
    final int q,p,d,B,t,u,v,h;
    final long L;
    final long[] base,projective;
    final int[] powers,logs,plusOne;
    final int[][] scales;
    final int[] degrees,others;
    int live,admissible;
    CubicCoverage(String row){
        String[] r=row.split(",",-1);
        q=Integer.parseInt(r[0]);p=Integer.parseInt(r[1]);d=Integer.parseInt(r[2]);
        B=Integer.parseInt(r[3]);t=Integer.parseInt(r[4]);u=Integer.parseInt(r[5]);v=Integer.parseInt(r[6]);
        base=primes(r[7]);projective=primes(r[8]);
        h=q-1; L=(long)q*q+q+1;
        require(q>=2 && q<=400000 && d>=1 && d<=20);
        powers=new int[2*h];logs=new int[q];plusOne=new int[q];
        Arrays.fill(logs,-1);
        int a=1;
        for(int j=0;j<h;j++){
            require(a>0&&a<q&&logs[a]==-1);
            logs[a]=j;powers[j]=powers[j+h]=a;a=rawTimes(a,v);
        }
        require(a==1);
        for(int j=0;j<h;j++)plusOne[j]=rawAddOne(powers[j]);
        others=Arrays.stream(base).filter(rp->rp>3).mapToInt(l->(int)l).toArray();
        degrees=new int[q+2];
        scales=new int[q+2][];
        for(int j=0;j<q+2;j++){
            if(eligible(j)){admissible++;live++;}
            else degrees[j]=-2;
        }
    }

    int rawAddOne(int a){return a%p==p-1?a-(p-1):a+1;}
    int rawTimes(int a,int b){
        if(d==1)return (int)((long)a*b%p);
        if(d==2){
            int i=a%p,j=a/p,l=b%p,m=b/p;
            long c=(long)j*m;
            return (int)Math.floorMod((long)i*l-c*(B%p),p)
                +p*(int)Math.floorMod((long)i*m+(long)j*l-c*(B/p),p);
        }
        int[] z=new int[2*d-1];
        for(int i=0;i<d;i++,a/=p){
            int r=b;
            for(int j=0;j<d;j++,r/=p)z[i+j]+=(a%p)*(r%p);
        }
        for(int k=2*d-2;k>=d;k--){
            int b0=B,w=Math.floorMod(z[k],p);
            for(int j=0;j<d;j++,b0/=p)z[k-d+j]-=w*(b0%p);
        }
        int f=0;
        for(int i=d-1;i>=0;i--)f=f*p+Math.floorMod(z[i],p);
        return f;
    }
    int mul(int a,int b){return a==0||b==0?0:powers[logs[a]+logs[b]];}
    int neg(int a){return p==2||a==0?a:powers[logs[a]+h/2];}
    int add(int a,int b){
        if(d==1)return a+b>=q?a+b-q:a+b;
        if(p==2)return a^b;
        if(a==0)return b;if(b==0)return a;
        int j=logs[b]-logs[a];
        return mul(a,plusOne[j<0?j+h:j]);
    }
    int[] mult(int a){
        int[] w=new int[q];
        for(int i=1;i<q;i++)w[i]=mul(a,i);
        return w;
    }
    boolean eligible(int j){
        // j<q encodes normalized (1,j), j=q or q+1 encodes (0,v^(j-q)).
        if(j<q)return !(p!=3 && q%3==2 && mul(3%p,j)==1);
        if(p==2)return j==q;
        return p!=3 || ((j-q+h/2)&1)==0;
    }
    // Test whether one forbidden residue per remaining prime can meet every
    // exponent still in the bit mask. Branch on who meets its lowest bit.
    boolean hit(int[] a,long bits,int avail){
        if(bits==0)return true;
        if(avail==0)return false;
        if(Long.bitCount(bits)<=Integer.bitCount(avail))return true;
        int pos=Long.numberOfTrailingZeros(bits);
        for(int v=avail;v!=0;v&=v-1){
            int m=Integer.numberOfTrailingZeros(v),r=others[m];
            long residual=0;
            for(long w=bits&(bits-1);w!=0;w&=w-1)
                if((a[Long.numberOfTrailingZeros(w)]-a[pos])%r!=0)residual|=w&-w;
            if(hit(a,residual,avail^(1<<m)))return true;
        }
        return false;
    }
    boolean covers(int j,int[] a,int size){
        long even=0,odd=0;
        int mask=(1<<others.length)-1;
        require(others.length<30 && size>=0 && size<=64);
        if(p==2 || (p==3 && (j==0||j==1))){
            long all=size==64?-1L:(1L<<size)-1;
            return !hit(a,all,mask);
        }
        for(int i=0;i<size;i++){
            if((a[i]&1)==0)even|=1L<<i;else odd|=1L<<i;
        }
        return !hit(a,even,mask)&&!hit(a,odd,mask);
    }
    void offer(int j,int e){
        int n=degrees[j];
        if(n<0)return;
        if(scales[j]==null)scales[j]=new int[32];
        int[] a=scales[j];
        a[n++]=e;
        if((n==4||n==8||n==16||n==32) && covers(j,a,n)){
            degrees[j]=-1;scales[j]=null;live--;return;
        }
        // Dropping candidates can only make a success harder to certify.
        degrees[j]=n==32?0:n;
    }

    String run(){
        int[] a=mult(t),b=mult(neg(u)),c=mult(v);
        int[] d0=mult(u),e=mult(neg(mul(v,t))),f=mult(mul(v,v));
        int x=3%p,y=t,z=add(mul(t,t),neg(mul(2%p,u)));
        int X=3%p,Y=u,Z=add(mul(u,u),neg(mul(2%p,mul(t,v))));
        long stop=Math.min(L,600L*q);
        int block=1<<16;
        boolean[] skip=new boolean[block];
        long i=0;
        while(i<stop && live>0){
            Arrays.fill(skip,false);
            for(long r:projective){
                for(long k=(r-i%r)%r;k<block;k+=r)skip[(int)k]=true;
            }
            int size=(int)Math.min(stop-i,block);
            for(int pos=0;pos<size && live>0;pos++,i++){
                if(!skip[pos]){
                    if(x!=0){
                        int k=h-logs[x];
                        int j=0;
                        if(X!=0){j=logs[X]+2*k;if(j>=h)j-=h;if(j>=h)j-=h;j=powers[j];}
                        if(degrees[j]>=0)offer(j,(int)((i+3L*k)%h));
                    }else if(X!=0){
                        int j=p==2?0:logs[X]&1;
                        int r=(j-logs[X]+2*h)%h;
                        if((r&1)!=0)r+=h;
                        int k=r/2;
                        offer(q+j,(int)((i+3L*k)%h));
                        if(p!=2)offer(q+j,(int)((i+3L*(k+h/2))%h));
                    }
                }
                int next=add(add(a[z],b[y]),c[x]);
                int dual=add(add(d0[Z],e[Y]),f[X]);
                x=y;y=z;z=next;
                X=Y;Y=Z;Z=dual;
            }
        }
        StringJoiner left=new StringJoiner(" ");
        if(live>0){
            for(int j=0;j<q+2;j++)if(degrees[j]>=0){
                if(covers(j,scales[j],degrees[j]))live--;
                else left.add(Integer.toString(j));
            }
        }
        require((left.length()==0)==(live==0));
        return q+","+admissible+","+i+","+live+","+left;
    }
    public static void main(String[] args)throws Exception{
        Path path=Path.of("cubic_seeds.csv");
        
        int lo=args.length>1?Integer.parseInt(args[1]):0;
        int hi=args.length>2?Integer.parseInt(args[2]):Integer.MAX_VALUE;
        List<String> lines=Files.readAllLines(path);
        ArrayList<String> out=new ArrayList<>();
        out.add("Q,classes,steps,residual,indices");
        long start=System.nanoTime();
        int pending=0;
        for(int j=1;j<lines.size();j++){
            String s=lines.get(j);
            int q=Integer.parseInt(s.substring(0,s.indexOf(',')));
            if(q<lo||q>hi)continue;
            CubicCoverage C=new CubicCoverage(s);
            String r=C.run();out.add(r);
            if(C.live>0){pending++;System.out.println("residual "+r);}
            if(j%100==0)System.out.printf("row %d Q=%d time=%.1f s%n",j,q,(System.nanoTime()-start)*1e-9);
        }
        System.out.println("Fields: "+(out.size()-1)+", residual fields: "+pending);
        Path dst=Path.of("cubic_coverage.csv");
        if(lo>0||hi<Integer.MAX_VALUE)return;
        require(out.equals(Files.readAllLines(dst)));
    }
}
