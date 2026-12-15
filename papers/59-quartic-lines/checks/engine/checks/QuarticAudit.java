/*
 * A second, small-field computation without projective line orbits,
 * character bounds on individual rows, angular tables or sampling.
 * A fresh primitive quartic quotient provides the logarithms.
 */
import java.io.*;
import java.nio.file.*;
import java.util.*;

public final class QuarticAudit {
    static void require(boolean s) { if (!s) throw new ArithmeticException(); }
    final int q,p,f,e,order,period;
    final int[] primes;
    final int[][] add,times;
    final int[] inv;
    int[] polynomial;
    int[] index;
    static int[] factors(int n){
        ArrayList<Integer> v=new ArrayList<>();
        for(int a=2; a<=n/a; a++){
            if(n%a!=0)continue;
            v.add(a);
            do{n/=a;}while(n%a==0);
        }
        if(n>1)v.add(n);
        return v.stream().mapToInt(i->i).toArray();
    }
    int operation(int a,int b,boolean mul){
        if(e==1)return (mul?a*b:a+b)%p;
        int[] w=new int[2*e];
        for(int i=0;i<e;i++,a/=p) {
            if(mul) {
                for(int j=0,y=b;j<e;j++,y/=p)w[i+j]+=(a%p)*(y%p);
            } else {
                w[i]=a%p+b%p;
                b/=p;
            }
        }
        for(int i=w.length-1;i>=e;i--){
            int v=f;
            for(int j=0;j<e;j++,v/=p)w[i-e+j]-=Math.floorMod(w[i],p)*(v%p);
        }
        int z=0;
        for(int i=e-1;i>=0;i--)z=z*p+Math.floorMod(w[i],p);
        return z;
    }
    int[] coeff(int i){
        return new int[]{i%q,i/q%q,i/q/q%q,i/q/q/q};
    }
    int encode(int[] x){return x[0]+q*(x[1]+q*(x[2]+q*x[3]));}
    int[] product(int[] a,int[] b) {
        int[] w=new int[7];
        for(int i=0;i<4;i++)for(int j=0;j<4;j++)
            w[i+j]=add[w[i+j]][times[a[i]][b[j]]];
        // T^4 = polynomial[0] + ... + polynomial[3] T^3.
        for(int i=6;i>=4;i--)for(int j=0;j<4;j++)
            w[i-4+j]=add[w[i-4+j]][times[w[i]][polynomial[j]]];
        return Arrays.copyOf(w,4);
    }
    int power(int exponent){
        int[] x={0,1,0,0}, y={1,0,0,0};
        while(exponent>0) {
            if((exponent&1)!=0)y=product(y,x);
            x=product(x,x); exponent/=2;
        }
        return encode(y);
    }
    boolean primitive(int code){
        polynomial=coeff(code);
        if(polynomial[0]==0 || power(order)!=1)return false;
        for(int l:primes)if(power(order/l)==1)return false;
        return true;
    }
    void directLogs(){
        // One value for each direction of F_q^4, normalised at
        // the last nonzero coefficient. 0 is the constant direction.
        int generator=power(period);
        require(generator>0 && generator<q);
        int[] shift=new int[q];
        int cur=1;
        for(int j=0;j<q-1;j++){
            require(j==0 || cur!=1);
            shift[cur]=(j==0?0:order-period*j);
            cur=times[generator][cur];
        }
        require(cur==1);
        index=new int[period];
        Arrays.fill(index,-1);
        int a=1,b=0,c=0,d=0;
        for(int j=0;j<period;j++){
            int scale=d!=0?d:c!=0?c:b!=0?b:a;
            int[] t=times[inv[scale]];
            int k=(d!=0?1+q+q*q+t[a]+q*(t[b]+q*t[c]):
                   c!=0?1+q+t[a]+q*t[b]:b!=0?1+t[a]:0);
            require(scale!=0 && k>=0 && k<period && index[k]<0);
            index[k]=j+shift[scale]; // less than order
            int[] s=times[d];
            d=add[c][s[polynomial[3]]]; c=add[b][s[polynomial[2]]];
            b=add[a][s[polynomial[1]]]; a=s[polynomial[0]];
        }
        require(a==generator && b+c+d==0);
    }
    final int[][] digits,alive,counts;
    final int[] answer,free;
    QuarticAudit(String line){
        String[] in=line.split(",",-1);
        q=Integer.parseInt(in[0]);p=Integer.parseInt(in[1]);e=Integer.parseInt(in[2]);f=Integer.parseInt(in[3]);
        require(q>=2&&q<=199);
        order=q*q*q*q-1;period=order/(q-1);
        primes=factors(order);
        int k=primes.length;
        add=new int[q][q];times=new int[q][q];inv=new int[q];
        for(int i=0;i<q;i++)for(int j=0;j<q;j++){
            add[i][j]=operation(i,j,false);
            times[i][j]=operation(i,j,true);
            if(times[i][j]==1)inv[i]=j;
        }
        for(int i=1;i<q;i++)require(inv[i]!=0);
        Random random=new Random(10171L+q);
        for(int tries=0;;tries++){
            require(tries<10000);
            if(primitive(random.nextInt(order)+1))break;
        }
        directLogs();
        digits=new int[k][q];alive=new int[k+1][q];
        counts=new int[k][];
        answer=new int[k];free=new int[k];
        for(int j=0;j<k;j++)counts[j]=new int[primes[j]];
    }
    boolean bad(int j,int end,int n){
        if(n==0)return true;
        if(j==end)return false;
        if(n<=end-j){
            for(int i=0;i<n;i++){
                int k=free[j+i];answer[k]=digits[k][alive[j][i]];
            }
            return true;
        }
        int bound=0;
        for(int c=j;c<end;c++){
            int k=free[c];
            int[] v=digits[k],h=counts[k];
            int max=0;
            for(int i=0;i<n;i++)max=Math.max(max,++h[v[alive[j][i]]]);
            for(int i=0;i<n;i++)h[v[alive[j][i]]]=0;
            bound+=max;
            if(bound>=n)break;
        }
        if(bound<n)return false;
        int k=free[j];int[] v=digits[k],h=counts[k];
        boolean result=false;
        for(int i=0;i<n;i++){
            int a=v[alive[j][i]];
            if(h[a]!=0)continue;
            h[a]=1;
            int m=0;
            for(int t=0;t<n;t++){
                int w=alive[j][t];
                if(v[w]!=a)alive[j+1][m++]=w;
            }
            answer[k]=a;
            if(bad(j+1,end,m)){result=true;break;}
        }
        for(int i=0;i<n;i++)h[v[alive[j][i]]]=0;
        if(!result)answer[k]=0;
        return result;
    }
    boolean fails(boolean translate){
        int end=0,n=0;
        Arrays.fill(answer,0);
        for(int i=0;i<primes.length;i++)if(!translate||period%primes[i]!=0)free[end++]=i;
        rows:for(int j=0;j<q;j++){
            if(translate)for(int k=0;k<primes.length;k++)
                if(period%primes[k]==0&&digits[k][j]==0)continue rows;
            alive[0][n++]=j;
        }
        boolean result=bad(0,end,n);
        if(result)for(int i=0;i<q;i++){
            boolean blocked=false;
            for(int j=0;j<primes.length;j++)if(digits[j][i]==answer[j])blocked=true;
            require(blocked);
        }
        return result;
    }
    String witness(int start,boolean translate){
        int m=translate?period:1;
        int z=0;
        for(int j=0;j<primes.length;j++){
            int l=primes[j];
            if(translate&&period%l==0){require(answer[j]==0);continue;}
            while((z+answer[j])%l!=0)z+=m;
            m*=l;
            require(0<=z && z<m && m<=order);
        }
        int b=power(z),x=power(index[start]);
        int w=encode(product(coeff(x),coeff(b)));
        require(x%q==0 && b!=0 && w!=0);
        if(translate){require(b<q);b=1;}
        return w+" "+b;
    }
    static int gcd(int a,int b) {
        while(b!=0){int t=a%b;a=b;b=t;}return a;
    }
    static final ArrayList<String> census=new ArrayList<>(),orbits=new ArrayList<>();
    void exhaustive(int expectedL,int expectedT){
        // Independent check of all multipliers for every q up to 73.
        int r=1;for(int l:primes)r*=l;
        int aPart=gcd(r,period),bPart=r/aPart;
        long[] table=new long[2*r];
        long current=0;
        for(int x=2*r+62;x>=0;x--){
            current=(current<<1)|(gcd(x,r)>1?1:0);
            if(x<2*r)table[x]=current;
        }
        int[] baseLog=new int[q];
        int h=power(period);
        for(int j=0,y=1;j<q-1;j++,y=times[y][h])baseLog[y]=period*j;
        int[] step=new int[period],multiply=new int[period];
        int il=0,it=0,totalT=0;
        TreeSet<Long> failures=new TreeSet<>();
        int[] offset=new int[q];
        for(int start=1;start<period;start+=q){
            if(index[start]%(q*q+1)==0)continue;
            for(int j=0;j<q;j++)offset[j]=index[start+j]%r;
            boolean badL=false,badT=false;
            for(int z=0;z<r;z+=64) {
                long mask=r-z>=64?-1L:(1L<<(r-z))-1;
                for(int j=0;mask!=0 && j<q;j++)mask&=table[z+offset[j]];
                while(mask!=0){
                    int x=z+Long.numberOfTrailingZeros(mask);
                    mask&=mask-1;
                    require(x<r);
                    failures.add((long)start*r+x);badL=true;
                    if(x%aPart==0){badT=true;totalT++;}
                }
            }
            if(!badL)continue;
            il++;if(badT)it++;
            int[] w=coeff(power((int)((long)p*index[start]%order)));
            int lead=w[3]!=0?w[3]:w[2]!=0?w[2]:w[1];
            require(lead!=0);
            int[] t=times[inv[lead]];
            int k=w[3]!=0?1+q+q*q+q*(t[w[1]]+q*t[w[2]]):
                w[2]!=0?1+q+q*t[w[1]]:1;
            step[start]=k;multiply[start]=baseLog[lead]%r;
        }
        require(il==expectedL && it==expectedT);
        int totalL=failures.size(),nl=0,nt=0;
        while(!failures.isEmpty()){
            long a=failures.first(),x=a;
            int from=(int)(a/r),b=(int)(a%r),len=0;
            boolean translates=b%aPart==0;
            do{
                require(failures.remove(x));
                int pos=(int)(x/r),z=(int)(x%r);
                require(translates==(z%aPart==0));
                x=(long)step[pos]*r+((long)p*z+multiply[pos])%r;
                len++;
                require(len<=4*e);
            }while(x!=a);
            require(4*e%len==0);
            orbits.add(q+","+power(index[from])+","+b+","+len+","+(translates?1:0));
            nl++;if(translates)nt++;
        }
        long Lcount=totalL*(long)(order/r),Tcount=totalT*(long)((q-1)/bPart);
        census.add(q+","+r+","+il+","+it+","+totalL+","+totalT+","+Lcount+","+Tcount+","+nl+","+nt);
    }
    String run(){
        int seen=0,lines=0,trans=0,skip=0;
        String lw="-",tw="-";
        for(int start=1;start<period;start+=q){
            if(index[start]%(q*q+1)==0){skip++;continue;}
            seen++;
            for(int j=0;j<primes.length;j++){
                int l=primes[j];
                for(int k=0;k<q;k++)digits[j][k]=index[start+k]%l;
            }
            if(fails(false)){
                lines++;
                if(lw.equals("-"))lw=witness(start,false);
                if(fails(true)){
                    trans++;
                    if(tw.equals("-"))tw=witness(start,true);
                }
            }
        }
        require(skip==1 && seen==q*(q+1));
        if(q<=73)exhaustive(lines,trans);
        return q+","+encode(polynomial)+","+seen+","+lines+","+trans+","+lw+","+tw;
    }
    public static void main(String[] args)throws Exception{
        List<String> table=Files.readAllLines(Path.of("results/quartic_seeds.csv"));
        ArrayList<String> out=new ArrayList<>();
        census.add("q,radical,directions_L,directions_T,classes_L,classes_T,lines_L,cosets_T,orbits_L,orbits_T");
        orbits.add("q,theta,exponent,length,has_translate");
        out.add("q,T4,directions,failing_direction_L,failing_direction_T,example_L,example_T");
        for(String line:table.subList(1,table.size())){
            int q=Integer.parseInt(line.split(",")[0]);
            if(q>199)break;
            String row=new QuarticAudit(line).run();out.add(row);
            if(!row.endsWith(",-,-")||q>190)System.out.println(row);
        }
        require(out.size()==61);
        Path target=Path.of("results/quartic_affine.csv");
        if(Arrays.asList(args).contains("--write"))Files.writeString(target,String.join("\n",out)+"\n");
        else require(out.equals(Files.readAllLines(target)));
        Path totals=Path.of("results/quartic_census.csv"),reps=Path.of("results/quartic_orbits.csv");
        if(Arrays.asList(args).contains("--write")){
            Files.writeString(totals,String.join("\n",census)+"\n");
            Files.writeString(reps,String.join("\n",orbits)+"\n");
        }else require(census.equals(Files.readAllLines(totals)) && orbits.equals(Files.readAllLines(reps)));
        System.out.println("PASS. Direct degree-four quotients through q=199.");
    }
}
