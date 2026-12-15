/*
 * Exact quartic line and translate search. The input comes from
 * quartic.py, which checks all prime factors and the field seeds.
 * Run from the root of the distribution, with a 64-bit JDK 21 or later.
 */
import java.nio.file.*;
import java.util.*;

public final class QuarticLines {
    static void need(boolean v){if(!v)throw new IllegalStateException("check failed");}
    static int[] ps(String t){return t.isEmpty()?new int[0]:Arrays.stream(t.split(" ")).mapToInt(Integer::parseInt).toArray();}
    final int q,p,d,F,u,v,c,n,h,L,m;
    final long size;
    final boolean odd;
    final int[] B,G,J,A,exp,log,add1,dir,adj,first,second,angle;
    final int M;
    static long pair(int a,int b){return ((long)a<<32)|b;}
    static int a(long x){return (int)(x>>>32);}
    static int b(long x){return (int)x;}
    int raw(int a,int b){
        if(d==1)return (int)((long)a*b%p);
        int[] w=new int[2*d-1];
        for(int i=0;i<d;i++,a/=p)for(int j=0,s=b;j<d;j++,s/=p)
            w[i+j]+=a%p*(s%p);
        for(int i=w.length-1;i>=d;i--){
            int x=Math.floorMod(w[i],p),s=F;
            for(int j=0;j<d;j++,s/=p)w[i-d+j]-=x*(s%p);
        }
        int y=0;
        for(int i=d-1;i>=0;i--)y=y*p+Math.floorMod(w[i],p);
        return y;
    }
    int neg(int x){return x==0||!odd?x:exp[log[x]+h];}
    int mul(int x,int y){return x==0||y==0?0:exp[log[x]+log[y]];}
    int add(int x,int y){
        if(d==1)return x+y>=q?x+y-q:x+y;
        if(!odd)return x^y;
        if(x==0||y==0)return x+y;
        int t=add1[n+log[y]-log[x]];
        return t<0?0:exp[log[x]+t];
    }
    int sub(int x,int y){
        if(d==1)return x>=y?x-y:x-y+q;
        return add(x,neg(y));
    }
    long sum(long x,long y){return pair(add(a(x),a(y)),add(b(x),b(y)));}
    long opp(long x){return pair(neg(a(x)),neg(b(x)));}
    long times(long x,long y){
        int w=mul(b(x),b(y));
        return pair(add(mul(a(x),a(y)),mul(u,w)),add(add(mul(a(x),b(y)),mul(b(x),a(y))),mul(v,w)));
    }
    long mod(long x){return Math.floorMod(x,size);}
    long code(long x){
        // g^s R^k, R=g^(q+1), s in [0,q], k in [0,q-2].
        int y=b(x),z=a(x);
        if(y==0){need(z!=0);return (long)L*log[z];}
        int s=dir[z==0?0:exp[n+log[z]-log[y]]];
        int k=log[y]-adj[s];
        return s+(long)L*(k<0?k+n:k);
    }
    long elt(long e){
        int s=(int)(e%L),k=(int)(e/L);
        return pair(first[s]<0?0:exp[first[s]+k],second[s]<0?0:exp[second[s]+k]);
    }
    QuarticLines(String row){
        String[] r=row.split(",",-1);
        q=Integer.parseInt(r[0]);p=Integer.parseInt(r[1]);d=Integer.parseInt(r[2]);F=Integer.parseInt(r[3]);
        u=Integer.parseInt(r[4]);v=Integer.parseInt(r[5]);c=Integer.parseInt(r[6]);need(r[7].equals("0"));
        n=q-1;h=n/2;L=q+1;size=(long)q*q-1;odd=p!=2;
        need(q>=2 && q<=53087 && d<=12 && c>0 && c<q);
        B=Arrays.stream(ps(r[8])).filter(x->x!=2).toArray();G=ps(r[9]);
        J=Arrays.stream(ps(r[10])).filter(x->x!=2).toArray();
        A=new int[G.length+J.length];
        System.arraycopy(G,0,A,0,G.length);System.arraycopy(J,0,A,G.length,J.length);
        Arrays.sort(A);
        m=odd?(int)(size/2+1):(int)size+2;
        need(m>0);
        log=new int[q];Arrays.fill(log,-1);exp=new int[2*n];add1=new int[2*n];
        int R=0;
        for(int i=0,x=u;i<d;i++,x/=p){
            int v0=x%p;
            if(v0!=0){int y=1;for(int j=0;j<i;j++)y*=p;R+=(p-v0)*y;}
        }
        int x=1;
        for(int k=0;k<n;k++){
            need(x!=0 && log[x]<0);exp[k]=exp[k+n]=x;log[x]=k;x=raw(x,R);
        }
        need(x==1);
        for(int k=0;k<n;k++){
            int y=exp[k];add1[k]=add1[n+k]=log[y%p==p-1?y-p+1:y+1];
        }
        dir=new int[q];adj=new int[L];first=new int[L];second=new int[L];
        long t=pair(1,0),g=pair(0,1);
        for(int s=0;s<L;s++){
            first[s]=log[a(t)];second[s]=log[b(t)];
            if(s>0){
                need(b(t)!=0);
                int z=a(t)==0?0:exp[n+first[s]-second[s]];
                need(dir[z]==0);dir[z]=s;adj[s]=second[s];
            }
            t=times(t,g);
        }
        need(t==pair(R,0));
        for(int s=0;s<L;s++)need(code(elt(s))==s);
        M=odd?(h/2+1)*h:m;
        angle=new int[M];
        if(odd)angleOdd();else angleEven();
    }

    // For q odd an exponent e=s+(q+1)k is reduced modulo sign,
    // reciprocal and q-Frobenius. The table has (floor(h/2)+1)*h
    // entries; no array is indexed by an element of the quartic field.
    void angleOdd(){
        // Write (1+cZ)^j = A + B Z; Z^2=g. For x=B/A=g^e the
        // projective logarithm of 1+Zx is j modulo m=(q^2+1)/2.
        int[] T=new int[q],U=new int[q],V=new int[q];
        for(int i=0;i<q;i++){T[i]=mul(c,i);U[i]=mul(c,mul(u,i));V[i]=mul(c,mul(v,i));}
        int a0=1,a1=0,b0=0,b1=0,written=0;
        for(int j=1;j<=m/2;j++){
            int j0=add(a0,U[b1]),j1=add(a1,add(T[b0],V[b1]));
            b0=add(b0,T[a0]);b1=add(b1,T[a1]);a0=j0;a1=j1;
            int sa=a1==0?0:dir[a0==0?0:exp[n+log[a0]-log[a1]]];
            int sb=b1==0?0:dir[b0==0?0:exp[n+log[b0]-log[b1]]];
            int s=sb-sa;
            boolean inv=false;
            if(s<0)s+=L;
            if(s>h){s=q-s;inv=true;}
            if(2*s>h)continue;
            int k=(b1==0?log[b0]:log[b1]-adj[sb])-(a1==0?log[a0]:log[a1]-adj[sa]);
            if(sb<sa)k--;
            if(inv)k=-1-k;
            k=Math.floorMod(k,n);
            int pos=s*h+(k>=h?k-h:k);
            need(angle[pos]==0);
            angle[pos]=k>=h?m-j:j;
            written++;
        }
        need(written==M);
    }
    int lookup(long e){
        if(!odd)return angle[(int)e];
        int s=(int)(e%L),k=(int)(e/L);
        if(s>h){s=q-s;k=n-1-k;}
        boolean f=2*s>h;
        if(f){k+=s;if(k>=n)k-=n;s=h-s;}
        int r=angle[s*h+(k>=h?k-h:k)];
        if(k>=h)r=m-r;
        return f?(int)(m-(long)q*r%m):r;
    }
    void angleEven(){
        // Z^2=Z+g. Use the last two indices for x=infinity and x=0.
        Arrays.fill(angle,-1);
        long x=pair(1,0),y=0,g=pair(0,1),C=pair(c,0);
        for(int j=0;j<m;j++){
            int i=evenIndex(x,y);
            need(angle[i]<0);angle[i]=j;
            long t=sum(x,times(g,times(C,y)));
            y=sum(y,times(C,sum(x,y)));x=t;
        }
        need(y==0 && x!=0);
    }
    int evenIndex(long x,long y){
        return x==0?m-2:y==0?m-1:(int)mod(code(y)-code(x));
    }
    void auditAngles(){
        // A second pass with independent field-pair arithmetic. The small
        // fields check every angular value, the larger ones check a prefix.
        long x=pair(1,0),y=0,g=pair(0,1),C=pair(c,0);
        for(long j=0;j<Math.min(size+2,12000L);j++){
            int k=odd?(x==0||y==0?0:lookup(mod(code(y)-code(x)))):angle[evenIndex(x,y)];
            need(k==j%m);
            long w=sum(x,times(g,times(C,y)));
            y=sum(y,times(C,odd?x:sum(x,y)));x=w;
        }
    }

    // Stored in the natural order of t in P^1. q denotes infinity.
    int[] firstPrime,ang,base,mate,positions;
    long[] shifts;
    int family,idx;
    void setup(){
        firstPrime=new int[L];ang=new int[L];base=new int[L];mate=new int[L];
        positions=new int[L];shifts=new long[L];
    }
    // In odd characteristic the two types are split and nonsplit.
    // In even characteristic the representative is Z+i*g.
    void layout(int type){
        family=type;
        int span=type==0?n:L;
        if(!odd){
            for(int t=0;t<q;t++)mate[t]=t^1;
            mate[q]=q;
            return;
        }
        long kappa=elt(L/2),one=pair(1,0);
        need(times(kappa,kappa)==pair(exp[1],0));
        for(int j=0;j<span;j++){
            int t;
            if(type==0)t=exp[n-j];
            else if(2*j==L)t=q;
            else{
                long w=elt((long)n*j);
                long f=times(kappa,sum(one,opp(w))),g=sum(one,w);
                long z=f==0?0:elt(mod(code(f)-code(g)));
                need(b(z)==0);t=a(z);
            }
            positions[j]=t;
            if(t==q)shifts[t]=0;
            else shifts[t]=2*code(type==0?pair(t,0):sum(kappa,pair(t,0)));
            if(j>=span/2){
                int y=positions[j-span/2];mate[t]=y;mate[y]=t;
                need((shifts[y]-shifts[t])%L==0);
            }
        }
        if(type==0){mate[0]=0;mate[q]=q;}
        for(int i=0;i<L;i++)need(mate[mate[i]]==i);
    }
    void label(int t,long x,long y,boolean check){
        long w=times(y,y),N=sum(times(x,x),opp(times(pair(0,1),w)));
        if(!odd)N=sum(N,times(x,y));
        long s=code(N);
        int r=odd?(x==0||y==0?0:lookup(mod(code(y)-code(x)))):angle[evenIndex(x,y)];
        if(check)need(s%L==firstPrime[t] && s%n==base[t] && r==ang[t]);
        else {firstPrime[t]=(int)(s%L);base[t]=(int)(s%n);ang[t]=r;}
    }
    void makeRows(int i){
        idx=i;
        if(!odd){
            for(int t=0;t<q;t++)label(t,pair(t,i),pair(1,0),false);
            label(q,pair(1,0),0,false);return;
        }
        // x = g^(i+step*j). Pair it with -x.
        int step=family==0?L:n;
        int end=(family==0?n:L)/2;
        long e=i;
        for(int j=0;j<end;j++,e+=step){
            int t=positions[j],r=mate[t];
            int k=lookup(e);
            long y=elt(2*e+1);
            int c0=sub(1,a(y)),c1=neg(b(y));
            long N=code(pair(c0,c1));
            firstPrime[r]=firstPrime[t]=(int)((N+shifts[t])%L);
            base[t]=(int)((N+shifts[t])%n);
            base[r]=(int)((N+shifts[r])%n);
            ang[t]=k;ang[r]=m-k;
        }
        if(family==0){
            firstPrime[q]=ang[q]=base[q]=0;
            long s=2L*i+1+size/2;
            firstPrime[0]=(int)(s%L);base[0]=(int)(s%n);ang[0]=0;
        }
    }
    void checkRows(){
        long z=elt(idx),kappa=elt(L/2);
        for(int t=0;t<L;t++){
            long a=t==q?0:pair(t,0),x,y;
            if(!odd){x=t==q?pair(1,0):pair(t,idx);y=t==q?0:pair(1,0);}
            else if(family==0){x=t==q?pair(1,0):a;y=t==q?0:z;}
            else {x=t==q?pair(1,0):sum(kappa,a);y=t==q?opp(z):times(sum(kappa,opp(a)),z);}
            label(t,x,y,true);
        }
    }
    int reps(int type){
        if(!odd)return q;
        return type==0?h/2+1:(h-1)/2+1;
    }
    int col(int l,int t){return (L%l==0?firstPrime[t]:ang[t])%l;}
    void auditRows(){
        setup();
        for(int type=0;type<(odd?2:1);type++){
            layout(type);
            int len=reps(type);
            for(int i=0;i<len;i++)if(q<=400||i==0||i==len/2||i==len-1){
                makeRows(i);checkRows();
            }
        }
    }

    static long ceilRoot(long x){
        long r=(long)Math.sqrt(x);
        while(r*r<x)r++;
        while((r-1)*(r-1)>=x)r--;
        return r;
    }
    int geom(int l){
        if(L%l==0)return 2*(L/l);
        if(n%l==0)return 4*(n/l);
        return (int)(ceilRoot(2*((size+2)/l)+1)-1);
    }
    int[] geomA,geomB,weight,flat,table,cost,tmp;
    int[][] clr,pass;
    int depth;
    long[] error;
    void initProjective(){
        int a=A.length;
        geomA=Arrays.stream(A).map(this::geom).toArray();
        geomB=Arrays.stream(B).map(this::geom).toArray();
        clr=new int[a][];
        pass=new int[a+1][];
        weight=new int[a+1];weight[0]=1;
        pass[0]=new int[]{L};
        depth=0;int numer=1;
        error=new long[a+1];
        long root=ceilRoot(1000000L*q);
        error[0]=3*root;
        for(int k=1;k<=a;k++){
            int l=A[k-1];
            if(k>4||(long)weight[k-1]*l>300)break;
            weight[k]=weight[k-1]*l;
            numer*=2*(l-1);
            error[k]=(numer*3L*root+weight[k]-1)/weight[k];
            pass[k]=new int[weight[k]];
            depth=k;
        }
        for(int j=0;j<a;j++)if(A[j]<=8*L || j<depth)clr[j]=new int[L];
        flat=new int[L];
        table=new int[Math.max(65536,8*L)];cost=new int[weight[depth]];tmp=new int[weight[depth]];
    }
    void complements(int[] x,int k,int length){
        for(int j=0;j<k;j++){
            int step=weight[j],span=weight[j+1];
            for(int lo=0;lo<length;lo+=span){
                int end=lo+span;
                for(int r=lo;r<lo+step;r++){
                    int w=0;
                    for(int i=r;i<end;i+=step)w+=x[i];
                    for(int i=r;i<end;i+=step)x[i]=w-x[i];
                }
            }
        }
    }
    int priceB(int k,int id,int j){
        int best=geomB[j],l=B[j];
        for(int r=0;r<=k;r++){
            long z=(1000L*pass[r][id%weight[r]]+(l-1L)*error[r])/(1000L*l);
            if(z<best)best=(int)z;
        }
        return best;
    }
    void addTail(int k,int j){
        // Maximum covered class in column j, conditional on the first
        // k forbidden labels. Drop the last restrictions for big classes.
        int z=weight[k],l=A[j],r=k;
        int[] y=clr[j];
        while(r>=0 && (long)weight[r]*l>table.length)r--;
        if(y==null || r<0){
            for(int i=0;i<z;i++)cost[i]+=geomA[j];
            return;
        }
        int w=weight[r],size0=w*l;
        Arrays.fill(table,0,size0,0);
        if(w==1){for(int t=0;t<L;t++)table[y[t]]++;}
        else if(r==k){for(int t=0;t<L;t++)table[y[t]*w+flat[t]]++;}
        else {for(int t=0;t<L;t++)table[y[t]*w+flat[t]%w]++;}
        complements(table,r,size0);
        Arrays.fill(tmp,0,w,0);
        for(int i=0;i<size0;i+=w)for(int x=0;x<w;x++)tmp[x]=Math.max(tmp[x],table[i+x]);
        for(int id=0;id<z;id++)cost[id]+=Math.min(geomA[j],tmp[id%w]);
    }
    long plainSuccess;
    int universal(){
        // A valid value greater than zero certifies all punctures.
        for(int j=0;j<A.length;j++)if(clr[j]!=null){
            int[] data=L%A[j]==0?firstPrime:ang, out=clr[j];
            int l=A[j];
            for(int t=0;t<L;t++)out[t]=data[t]%l;
        }
        Arrays.fill(flat,0);
        int best=-L*32;
        for(int k=1;k<=depth;k++){
            int w=weight[k-1],z=weight[k];
            int[] y=clr[k-1],h=pass[k];
            Arrays.fill(h,0);
            for(int t=0;t<L;t++)h[flat[t]+=w*y[t]]++;
            complements(h,k,z);
            // Try a short core first. The bound on the loss from the
            // missing point is one, regardless of the other restrictions.
            if(k==1 && depth>=2 && A.length>4)continue;
            Arrays.fill(cost,0,z,1);
            for(int j=k;j<A.length;j++)addTail(k,j);
            int gap=L;
            for(int id=0;id<z;id++){
                int v=h[id]-cost[id];
                for(int j=0;j<B.length;j++)v-=priceB(k,id,j);
                gap=Math.min(gap,v);
            }
            best=Math.max(best,gap);
            if(best>0){plainSuccess++;return best;}
        }
        return best;
    }

    // Exact cover search. Each unused prime permits one forbidden label.
    int[] prime,solution,occ,touch;
    int[][] label,avail;
    int[] au,bi;
    int[] minus4;
    int pc;
    String failL="-",failT="-";
    long tested,exact;
    void initCover(){
        pc=B.length+A.length;
        prime=new int[pc];
        System.arraycopy(A,0,prime,0,A.length);System.arraycopy(B,0,prime,A.length,B.length);
        Arrays.sort(prime);
        solution=new int[pc];occ=new int[8*L];touch=new int[L];
        avail=new int[pc+1][L];label=new int[pc][L];
        au=new int[A.length];bi=new int[B.length];
        need(pc>0 && pc<25);
        for(int j=0;j<A.length;j++)au[j]=Arrays.binarySearch(prime,A[j]);
        for(int j=0;j<B.length;j++)bi[j]=Arrays.binarySearch(prime,B[j]);
        minus4=new int[q];
        for(int t=1;t<q;t++)minus4[t]=Math.floorMod(-4*log[t],n);
    }
    void fillA(){
        for(int j=0;j<A.length;j++){
            int z=au[j];
            for(int t=0;t<L;t++)label[z][t]=col(A[j],t);
        }
    }
    int normIndex(int t,int s){
        if(t==q||s==q)return base[t]; // for t=infinity the numerator is 1
        int x=base[t]+minus4[sub(t,s)];
        return x>=n?x-n:x;
    }
    int maximum(int j,int[] r,int M){
        int mx=0,len=0;int[] v=label[j];
        if(prime[j]>=occ.length){
            // This case is reached only in the general backtracking pass.
            // Sort the labels, without allocating a table of size q^2.
            for(int i=0;i<M;i++)touch[i]=v[r[i]];
            Arrays.sort(touch,0,M);
            int w=0;
            for(int i=0;i<M;i++){
                if(i==0||touch[i]!=touch[i-1])w=0;
                mx=Math.max(mx,++w);
            }
        }else{
            for(int i=0;i<M;i++){
                int x=v[r[i]];
                if(occ[x]++==0)touch[len++]=x;
                mx=Math.max(mx,occ[x]);
            }
            for(int i=0;i<len;i++)occ[touch[i]]=0;
        }
        return mx;
    }
    boolean cover(int depth,int M,int bits){
        int[] r=avail[depth];
        if(M==0)return true;
        if(bits==0)return false;
        if(M<=Integer.bitCount(bits)){
            for(int i=0;i<M;i++,bits&=bits-1){
                int j=Integer.numberOfTrailingZeros(bits);solution[j]=label[j][r[i]];
            }
            return true;
        }
        int reach=0;
        for(int c=bits;c!=0;c&=c-1){
            reach+=maximum(Integer.numberOfTrailingZeros(c),r,M);
            if(reach>=M)break;
        }
        if(reach<M)return false;
        int[] y=avail[depth+1];
        for(int c=bits;c!=0;c&=c-1){
            int j=Integer.numberOfTrailingZeros(c),x=label[j][r[0]];
            int v=0;
            for(int i=1;i<M;i++)if(label[j][r[i]]!=x)y[v++]=r[i];
            solution[j]=x;
            if(cover(depth+1,v,bits^(1<<j)))return true;
            solution[j]=0;
        }
        return false;
    }
    boolean full(int s,boolean translate){
        int M=0,bits=(1<<pc)-1;
        Arrays.fill(solution,0);
        if(translate)for(int z:au){
            bits^=1<<z;solution[z]=label[z][s];
        }
        outer:for(int t=0;t<L;t++)if(t!=s){
            if(translate)for(int z:au)if(label[z][s]==label[z][t])continue outer;
            avail[0][M++]=t;
            int x=normIndex(t,s);
            for(int j=0;j<B.length;j++)label[bi[j]][t]=x%B[j];
        }
        if(!cover(0,M,bits))return false;
        // Verify the full witness using the original rows.
        for(int t=0;t<L;t++)if(t!=s){
            boolean hit=false;
            for(int z:au)if(label[z][t]==solution[z])hit=true;
            int x=normIndex(t,s);
            for(int j=0;j<B.length;j++)if(x%B[j]==solution[bi[j]])hit=true;
            need(hit);
        }
        StringBuilder out=new StringBuilder(family+" "+idx+" "+s);
        for(int x:solution)out.append(" ").append(x);
        if(translate)failT=out.toString();else failL=out.toString();
        return true;
    }

    // Fast sufficient certificate on at most 128 rows per parity.
    // Columns store the low and high 64-bit parts of each colour class.
    // A failed certificate always falls back to an exact search.
    final class Sample{
        final int start;
        final int[] index=new int[L],rows=new int[128],codes=new int[128];
        int size1;
        final long[][] low=new long[pc][],high=new long[pc][];
        final int[][] ids=new int[pc][],reduce=new int[B.length][];
        final int[] len=new int[pc];
        final long[] packed=new long[128];
        long left,right;
        Sample(){
            start=odd?1:0;
            for(int j=start;j<pc;j++){
                int z=Arrays.binarySearch(B,prime[j]);
                int slots=z<0?Math.min(prime[j],128):prime[j];
                low[j]=new long[slots];high[j]=new long[slots];
                ids[j]=new int[Math.min(slots,128)];
                if(z>=0){reduce[z]=new int[n];for(int i=0;i<n;i++)reduce[z][i]=i%prime[j];}
            }
        }
        void build(int parity){
            Arrays.fill(index,-1);size1=0;
            for(int t=0;t<L && size1<128;t++)if(!odd || firstPrime[t]%2==parity){
                rows[size1]=t;index[t]=size1++;
            }
            left=size1>=64?-1L:(1L<<size1)-1;
            right=size1<=64?0L:size1==128?-1L:(1L<<(size1-64))-1;
            for(int j:au)if(j>=start){
                long[] x=low[j],y=high[j];
                for(int i=0;i<size1;i++)packed[i]=((long)label[j][rows[i]]<<8)|i;
                Arrays.sort(packed,0,size1);
                int k=0;
                for(int i=0;i<size1;){
                    long v=packed[i]>>>8,l=0,h=0;
                    do{
                        int a=(int)(packed[i++]&255);
                        if(a<64)l|=1L<<a;else h|=1L<<a;
                    }while(i<size1 && packed[i]>>>8==v);
                    x[k]=l;y[k]=h;ids[j][k]=k;k++;
                }
                len[j]=k;
            }
        }
        // If at most 'remaining' rows are left, one per remaining prime
        // can be covered. Otherwise compare with a sum of maxima, then
        // split on the next prime and repeat on the residual set.
        boolean safe(int j,long a,long b){
            int M=Long.bitCount(a)+Long.bitCount(b);
            if(M<=pc-j)return false;
            if(j==pc)return true;
            int bound=0;
            for(int k=j;k<pc;k++){
                int m=1;
                long[] x=low[k],y=high[k];int[] p=ids[k];
                for(int i=0;i<len[k];i++){
                    int r=p[i];
                    m=Math.max(m,Long.bitCount(a&x[r])+Long.bitCount(b&y[r]));
                }
                bound+=m;
                if(bound>=M)break;
            }
            if(bound<M)return true;
            if(prime[j]>13)return false;
            long[] x=low[j],y=high[j];int[] p=ids[j];
            for(int i=0;i<len[j];i++){
                int r=p[i];long u=a&~x[r],v=b&~y[r];
                if((u!=a||v!=b)&&!safe(j+1,u,v))return false;
            }
            return true;
        }
        boolean certify(int s){
            int z=index[s];
            long a=left,b=right;
            if(z>=0){if(z<64)a&=~(1L<<z);else b&=~(1L<<z);}
            for(int i=0;i<size1;i++)codes[i]=normIndex(rows[i],s);
            for(int v=0;v<B.length;v++){
                int j=bi[v];
                long[] x=low[j],y=high[j];
                int[] p=ids[j],red=reduce[v];
                int k=0;
                if(B[v]<=128){
                    Arrays.fill(x,0);Arrays.fill(y,0);
                    for(int i=0;i<Math.min(size1,64);i++)x[red[codes[i]]]|=1L<<i;
                    for(int i=64;i<size1;i++)y[red[codes[i]]]|=1L<<i;
                    for(int i=0;i<x.length;i++)if((x[i]|y[i])!=0)p[k++]=i;
                }else{
                    for(int i=0;i<len[j];i++){x[p[i]]=0;y[p[i]]=0;}
                    for(int i=0;i<size1;i++){
                        int c=red[codes[i]];
                        if((x[c]|y[c])==0)p[k++]=c;
                        if(i<64)x[c]|=1L<<i;else y[c]|=1L<<i;
                    }
                }
                len[j]=k;
            }
            return safe(start,a,b);
        }
    }
    Sample evenRows,oddRows;
    void initFast(){evenRows=new Sample();if(odd)oddRows=new Sample();}
    boolean directions(int gap){
        if(gap>0)return false;
        fillA();
        evenRows.build(0);if(odd)oddRows.build(1);
        for(int s=0;s<L;s++)if(mate[s]>=s){
            tested++;
            if(failL.equals("-")){
                if(evenRows.certify(s) && (!odd||oddRows.certify(s)))continue;
                exact++;
                if(!full(s,false))continue;
            }
            if(full(s,true))return true;
        }
        return false;
    }


    static String scan(String line){
        QuarticLines f=new QuarticLines(line);
        f.auditAngles();f.auditRows();f.initProjective();f.initCover();f.initFast();
        int min=f.L,live=0;
        long sum=0;
        outer:for(int type=0;type<(f.odd?2:1);type++){
            f.layout(type);
            int len=f.reps(type);
            for(int i=0;i<len;i++){
                f.makeRows(i);
                int r=f.universal();
                min=Math.min(min,r);
                sum+=r;
                if(r<=0)live++;
                if(f.directions(r))break outer;
            }
        }
        return f.q+","+f.plainSuccess+","+live+","+min+","+sum+","+f.tested+","+f.exact+","+f.failL+","+f.failT;
    }
    public static void main(String[] args)throws Exception{
        boolean write=Arrays.asList(args).contains("--write");
        boolean range=Arrays.asList(args).contains("--range");
        int lo=range?Integer.parseInt(args[1]):2,hi=range?Integer.parseInt(args[2]):53087;
        need(!write||!range);
        List<String> rows=Files.readAllLines(Path.of("results/quartic_seeds.csv"));
        Path target=Path.of("results/quartic_lines.csv");
        String prefix="q,universal,local,min_bound,sum_bounds,punctures,exact,line_obstruction,translate_obstruction";
        need(rows.size()==622);
        List<String> ref=write?null:Files.readAllLines(target);
        if(!write)need(ref.size()==rows.size()&&ref.get(0).equals(prefix));
        String[] out=new String[rows.size()];out[0]=prefix;
        long st=System.nanoTime();
        int done=0;
        for(int j=rows.size()-1;j>0;j--){
            String line=rows.get(j);
            int q=Integer.parseInt(line.split(",")[0]);if(q<lo||q>hi)continue;
            String z=scan(line);
            if(!write&&!z.equals(ref.get(j)))throw new IllegalStateException("disagreement at "+z);
            out[j]=z;
            done++;
            if(q>12000||done%25==0||!z.endsWith(",-,-"))
                System.out.println(done+" fields, q="+q+", "+(System.nanoTime()-st)/1000000000+" s");
        }
        if(!range)need(done==621);
        if(write)Files.writeString(target,String.join("\n",out)+"\n");
        System.out.println("PASS. Quartic line and translate search, "+done+" fields.");
    }
}
