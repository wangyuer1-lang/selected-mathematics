import java.util.*;
/**
 * Alternative generation check. Rows are sorted unsigned integers.
 * Split runs of identical prefixes, compare Hamming distances, and test
 * column independence directly over F_37. Cards.java is shared.
 */
public final class Distance {
    static final int m=Integer.getInteger("m",8);
    static long[] prefix=new long[8], families=new long[8], counts=new long[8];
    static int[] largest=new int[8],weight=new int[8];
    static int[][] dist=new int[8][8];
    static int[] inv=new int[37];
    static int[][] temp=new int[8][8];
    static boolean independent(int[] rows,int h) {
        // Subtract the first row to remove the column of ones.
        for(int i=1;i<m;i++) for(int j=0;j<h;j++)
            temp[i][j]=((rows[i]>>j&1)-(rows[0]>>j&1)+37)%37;
        for(int j=0;j<h;j++){
            int p=j+1;
            while(p<m&&temp[p][j]==0)p++;
            if(p==m)return false;
            int[] top=temp[p];temp[p]=temp[j+1];temp[j+1]=top;
            for(int i=j+2;i<m;i++){
                int times=(37-temp[i][j])*inv[top[j]]%37;
                for(int k=j+1;k<h;k++) temp[i][k]=(temp[i][k]+times*top[k])%37;
            }
        }
        return true;
    }
    static boolean separated(int[] a,int[] b) {
        int i=0,j=0;
        while(i<m&&j<m) {
            if(a[i]==b[j])return false;
            if(a[i]<b[j])i++;else j++;
        }
        return true;
    }
    static void compare(int h,List<int[]> family) {
        int[][] list=family.toArray(int[][]::new);
        int n=list.length;
        if(n<3)return;
        Cards.Images tests=null;
        for(int i=0;i<n;i++) for(int j=0;j<i;j++) if(separated(list[i],list[j]))
            for(int k=0;k<j;k++)if(separated(list[j],list[k])&&separated(list[i],list[k])){
                if(tests==null)tests=new Cards.Images(h,list);
                tests.test(i,j,k);counts[h]++;
            }
    }
    static void split(int h,int[] old,int[] cur,int p,int need,int w,
                      Map<Integer,List<int[]>> bucket) {
        if(p==m) {
            int code=w, opp=m-w;
            for(int j=0;j<h;j++) {
                int d=0;
                for(int i=0;i<m;i++)d+=(cur[i]^(old[i]>>(h-1-j)))&1;
                // Each earlier column must beat this one on its own prefix.
                code=10*code+d;
                opp=10*opp+(m-d);
                if(opp<code)return;
            }
            int v=code;
            for(int j=h-1;j>=0;j--) {
                v/=10;
                if(v<dist[h][j])return;
            }
            bucket.computeIfAbsent(code,t->new ArrayList<>()).add(cur.clone());
            return;
        }
        int q=p+1;
        while(q<m&&old[q]==old[p])q++;
        for(int z=Math.max(0,need-(m-q));z<=Math.min(q-p,need);z++){
            for(int i=p;i<q;i++)cur[i]=2*old[i]+(q-i<=z?1:0);
            split(h,old,cur,q,need-z,w,bucket);
        }
    }
    static void walk(int h,List<int[]> family) {
        prefix[h]+=family.size();
        families[h]++;largest[h]=Math.max(largest[h],family.size());
        if(h>=5&&family.size()>=3)compare(h,family);
        if(h==m-1)return;
        var bucket=new HashMap<Integer,List<int[]>>();
        for(int[] rows:family) for(int w=(h==0?2:weight[h-1]);w<=m/2;w++)
            split(h,rows,new int[m],0,w,w,bucket);
        for(var pair:bucket.entrySet()) {
            var next=pair.getValue();
            if(!independent(next.get(0),h+1))continue;
            int key=pair.getKey();
            weight[h]=key;
            for(int j=0;j<h;j++)weight[h]/=10;
            System.arraycopy(dist[h],0,dist[h+1],0,h);
            dist[h+1][h]=key;
            walk(h+1,next);
        }
    }
    public static void main(String[] args)throws Exception {
        Cards.load();
        for(int j=1;j<37;j++)for(int k=1;k<37;k++)if(j*k%37==1)inv[j]=k;
        walk(0,List.of(new int[m]));
        System.out.println("size rank grams tables largest_family covered_triples");
        for(int h=5;h<m;h++)
           System.out.println(m+" "+h+" "+families[h]+" "+prefix[h]+" "+largest[h]+" "+counts[h]);
    }
}
