import java.util.ArrayList;
import java.util.Arrays;
import java.util.Random;

/** Distinguishing keys for marked component sizes with one large mark. */
public final class LargeMarks {
    static final int MAX=33;
    static final long[] x=new long[MAX],v=new long[MAX],w=new long[MAX],u1=new long[MAX];
    static final int[] split=new int[MAX],deg=new int[MAX],parts=new int[MAX];
    static final long[] a=new long[MAX],b=new long[MAX],c=new long[MAX],d=new long[MAX];
    static final ArrayList<Root> pool=new ArrayList<>();
    static final int[] begin=new int[MAX];
    static int n,m,used,mask,selection;
    static int[][] candidates;
    static long[] keys;
    static boolean emitting;
    static long total,search;
    static boolean recover;

    static class Root {
        int size,profile;
        int[] children;
        long[] f,g,h,l;
        long u,v1,v2,v12;
        long[] edge;
        Root(int size,int count,int weight){
            this.size=size;
            children=Arrays.copyOf(parts,count);
            profile=weight+split[size]+deg[count+1];
            f=Arrays.copyOf(a,size+1);
            g=Arrays.copyOf(b,size+1);
            h=Arrays.copyOf(c,size+1);
            l=Arrays.copyOf(d,size+1);
            for(int i=1;i<=size;i++){
                u+=x[i]*f[i];
                v1+=v[i]*f[i]+x[i]*g[i];
                v2+=w[i]*f[i]+x[i]*h[i];
                v12+=u1[i]*f[i]+w[i]*g[i]+v[i]*h[i]+x[i]*l[i];
            }
        }

        // The final branch is evaluated with a root component of size i
        // already present at the other endpoint.
        void prepare(int width){
            edge=new long[4*width];
            for(int i=1;i<=width;i++){
                long r0=x[i]*u,r1=x[i]*v1+v[i]*u,r2=x[i]*v2+w[i]*u;
                long r12=x[i]*v12+v[i]*v2+w[i]*v1+u1[i]*u;
                for(int j=1;j<=size;j++){
                    r0+=x[i+j]*f[j];
                    r1+=x[i+j]*g[j]+v[i+j]*f[j];
                    r2+=x[i+j]*h[j]+w[i+j]*f[j];
                    r12+=x[i+j]*l[j]+v[i+j]*h[j]+w[i+j]*g[j]+u1[i+j]*f[j];
                }
                int p=4*(i-1);
                edge[p]=r12;edge[p+1]=r2;edge[p+2]=r1;edge[p+3]=r0;
            }
        }
    }

    static void forest(int size,int count){
        Arrays.fill(a,1,size+1,0);Arrays.fill(b,1,size+1,0);Arrays.fill(c,1,size+1,0);Arrays.fill(d,1,size+1,0);
        a[1]=1;int k=1;
        for(int g=0;g<count;g++){
            Root r=pool.get(parts[g]);
            for(int i=k;i>0;i--){
                long A=a[i],B=b[i],C=c[i],D=d[i];
                a[i]=A*r.u;
                b[i]=A*r.v1+B*r.u;
                c[i]=A*r.v2+C*r.u;
                d[i]=A*r.v12+B*r.v2+C*r.v1+D*r.u;
                for(int j=1;j<=r.size;j++){
                    a[i+j]+=A*r.f[j];
                    b[i+j]+=B*r.f[j]+A*r.g[j];
                    c[i+j]+=C*r.f[j]+A*r.h[j];
                    d[i+j]+=D*r.f[j]+C*r.g[j]+B*r.h[j]+A*r.l[j];
                }
            }
            k+=r.size;
        }
    }

    // All child lists are nonincreasing in the canonical pool order.
    static boolean secondCopy(int count, Root branch){
        int[] other=branch.children;
        if(count!=other.length)return count>other.length;
        for(int i=0;i<count;i++){
            if(parts[i]!=other[i])return parts[i]>other[i];
        }
        return false;
    }

    static void process(int size,int count,int weight){
        if(!emitting){
            forest(size,count);
            pool.add(new Root(size,count,weight));return;
        }
        int[] group=candidates[(selection-weight-deg[count+1])&mask];
        if(group.length==0)return;
        int min=count==0?0:parts[0];
        if(group[group.length-1]<min)return;
        forest(size,count);
        for(int id:group){
            if(id<min)continue;
            Root branch=pool.get(id);
            if(2*m==n && secondCopy(count,branch))continue;
            long[] h=branch.edge;
            long value=0;
            for(int i=1,p=0;i<=size;i++,p+=4)
                value+=a[i]*h[p]+b[i]*h[p+1]+c[i]*h[p+2]+d[i]*h[p+3];
            if(!recover)keys[used++]=value;
            else if(value==search){
                StringBuilder s=new StringBuilder("(");
                code(s,id);
                for(int j=0;j<count;j++)code(s,parts[j]);
                System.err.println(s.append(')'));
            }
        }
    }
    static void code(StringBuilder s,int id){
        s.append('(');
        for(int p:pool.get(id).children)code(s,p);
        s.append(')');
    }
    static void bags(int left,int size,int top,int count,int weight){
        if(left==0){process(size,count,weight);return;}
        int high=Math.min(top,begin[left+1]-1);
        for(int i=high;i>=0;i--){
            Root branch=pool.get(i);
            parts[count]=i;
            bags(left-branch.size,size,i,count+1,weight+branch.profile);
        }
    }

    static void verify(int size){
        n=size;total=0;pool.clear();emitting=false;
        for(int k=1;k<=n/2;k++){
            begin[k]=pool.size();
            bags(k-1,k,pool.size()-1,0,0);
        }
        Arrays.fill(begin,n/2+1,MAX,pool.size());
        emitting=true;
        long[] ways=new long[MAX];ways[0]=1;
        int largest=0,batches=0;
        for(m=1;m<=n/2;m++){
            int start=begin[m],stop=begin[m+1];
            int width=n-m;
            for(int i=start;i<stop;i++){
                pool.get(i).prepare(width);
                for(int j=m;j<width;j++)ways[j]+=ways[j-m];
            }
            long upper=ways[width-1]*(stop-start);
            int groups=1;
            while(groups*11000000L<upper)groups*=2;
            mask=groups-1;
            candidates=new int[groups][];
            int[] sizes=new int[groups];
            for(int i=start;i<stop;i++)sizes[pool.get(i).profile&mask]++;
            for(int g=0;g<groups;g++)candidates[g]=new int[sizes[g]];
            Arrays.fill(sizes,0);
            for(int i=start;i<stop;i++){
                int g=pool.get(i).profile&mask;
                candidates[g][sizes[g]++]=i;
            }
            for(selection=0;selection<groups;selection++){
                used=0;
                bags(width-1,width,stop-1,0,0);
                Arrays.sort(keys,0,used);
                for(int i=1;i<used;i++)if(keys[i-1]==keys[i]){
                    recover=true;search=keys[i];bags(width-1,width,stop-1,0,0);
                    throw new AssertionError("duplicate n="+n+" m="+m+" bucket="+selection);
                }
                total+=used;largest=Math.max(largest,used);batches++;
            }
            for(int i=start;i<stop;i++)pool.get(i).edge=null;
            if(n>=26)System.err.println(n+" max branch through "+m+" subtotal "+total);
        }
        System.out.println(n+" marks "+total+" buckets "+batches+" max "+largest);
    }
    public static void main(String[] args){
        int first=Integer.parseInt(args[0]),last=Integer.parseInt(args[1]);
        keys=new long[18000000];
        for(int t=first;t<=last;t++){
            int k=(t+4)/3;
            Random rng=new Random(5127187);
        x[1]=rng.nextLong()|3;
        for(int i=1;i<MAX;i++){
            if(i>1)x[i]=x[i-1]*(1-x[1]);
            v[i]=i>=k?rng.nextLong():0;w[i]=rng.nextLong();
            u1[i]=i>=k?rng.nextLong():0;
        }
        for(int i=1;i<MAX;i++){split[i]=rng.nextInt();deg[i]=0;}
            verify(t);
        }
    }
}
