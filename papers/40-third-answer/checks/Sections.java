import java.io.*;
import java.util.*;
/** Triple census under greedy ordering of the common pair margins. */
public class Sections {
 static final int N=Integer.parseInt(System.getProperty("m","8")), mask=(1<<N)-1;
 static int pop(int v){return Integer.bitCount(v);}
 static int[] lower=new int[N];
 static int[] one=new int[N]; static int[][] gram=new int[N][N];
 static long[] groups=new long[N], tables=new long[N], triples=new long[N], maxima=new long[N];

 static int det(int n){
    int[][] a=new int[n][n];for(int i=0;i<n;i++)a[i]=Arrays.copyOf(gram[i],n);
    int den=1;
    for(int j=0;j<n-1;j++){
      int piv=a[j][j]; if(piv==0)return 0;
      for(int i=j+1;i<n;i++)for(int k=j+1;k<n;k++){
          long numerator=(long)piv*a[i][k]-(long)a[i][j]*a[j][k];
          if(numerator%den!=0)throw new AssertionError();
          a[i][k]=Math.toIntExact(numerator/den);
      }
      den=piv;
    }
    return a[n-1][n-1];
 }
 record Table(long word,int ties){
    int col(int i){return (int)(word>>>(8*i))&mask;}
    int row(int j,int h){int x=0;for(int i=0;i<h;i++)x|=(col(i)>>j&1)<<i;return x;}
 }
 static void emit(int h,List<Table> L){
    int n=L.size();
    long[] a=new long[n], b=new long[n];
    for(int i=0;i<n;i++){
       Table t=L.get(i);

       for(int j=0;j<N;j++){int x=t.row(j,h);if(x<64)a[i]|=1L<<x;else b[i]|=1L<<x;}
    }
    Cards.Images images=null;
    for(int i=0;i<n;i++)
      for(int j=0;j<i;j++)if((a[i]&a[j])==0&&(b[i]&b[j])==0)
       for(int k=0;k<j;k++)if(((a[i]|a[j])&a[k])==0&&((b[i]|b[j])&b[k])==0){
         triples[h]++;
         if(images==null) {
            int[][] rows=new int[n][];
            for(int t=0;t<n;t++) {
                rows[t]=new int[N];
                for(int j0=0;j0<N;j0++)rows[t][j0]=L.get(t).row(j0,h);
            }
            images=new Cards.Images(h,rows);
         }
         images.test(i,j,k);
       }
 }
 static void gen(int h,List<Table>L){
    groups[h]++; tables[h]+=L.size();maxima[h]=Math.max(maxima[h],L.size());
    if(h>=5&&L.size()>=3)emit(h,L);
    if(h==N-1)return;
    Map<Integer,List<Table>> next=new LinkedHashMap<>();
    for(Table t:L){
      cols:for(int col=1;col<mask;col++){
         if((t.ties&col&~(col>>>1))!=0)continue;
         int w=pop(col);
         if(w<2||2*w>N)continue;
         int key=w, other=N-w;
         for(int j=0;j<h;j++){
             if(key<lower[j])continue cols;
             int s=pop(col&t.col(j));key=key*8+s;other=other*8+(one[j]-s);
         }
         if(key>other)continue;
         next.computeIfAbsent(key, unused->new ArrayList<>()).add(new Table(t.word|((long)col<<(h*8)),t.ties&~(col^(col>>>1))));
      }
    }
    for(var e:next.entrySet()){
       int key=e.getKey();lower[h]=key;
       for(int j=h-1;j>=0;j--){gram[h+1][j+1]=gram[j+1][h+1]=key%8;key/=8;}
       one[h]=gram[0][h+1]=gram[h+1][0]=gram[h+1][h+1]=key;
       int value=det(h+2);
       if(value<0||value>1024)throw new AssertionError("Gram determinant");
       if(value>0)gen(h+1,e.getValue());
    }
 }
 public static void main(String[]argv)throws Exception{
  Cards.load();
  gram[0][0]=N;gen(0,List.of(new Table(0L,mask>>>1)));
  System.out.println("size rank grams tables largest_family covered_triples");
  for(int h=5;h<N;h++)System.out.println(N+" "+h+" "+groups[h]+" "+tables[h]+" "+maxima[h]+" "+triples[h]);
 }
}
