using System;
using System.Text;
using System.Collections.Generic;

namespace XtalRefine {
public sealed partial class Model {
 // Decode independent complete lines. Reduce in source order, including
 // line numbers, checksums and archive text. Mixed/extra column layouts
 // and any parse failure are handled by the serial decoder below.
 // Only this immutable, validated string can take the CIF writer's
 // single-pass path. Other callers and cached or edited models fall back
 // to checking every character and line at serialization time.
 internal string CheckedHklArchive {get;private set;}
 sealed class HklPart {
  internal bool SafeForCif=true;
  internal List<RawHklRow> Rows;
  internal int Start,End,Pos,Lines,Misaligned,Signed,Layout,MinH,MaxH,MinK,MaxK,MinL,MaxL;
  internal long Sum;
  internal bool Stopped;
  internal StringBuilder Archive;
  internal void Include(string text,int first,int end){
   if(end-first>2048||text[first]==';')SafeForCif=false;
   // Common LF input needs no StringBuilder and no per-record copy.
   if(Archive==null&&(first==Start||End>Start&&first==End+1&&text[End]=='\n')){End=end;return;}
   if(Archive==null){
    Archive=new StringBuilder();
    if(End>Start)Archive.Append(text,Start,End-Start);
   }
   if(Archive.Length!=0)Archive.Append('\n');
   Archive.Append(text,first,end-first);
   End=end;
  }
 }
 // Common 3I4,2F8[,I4] records are also unambiguous free-format rows
 // when each column starts with a space. Consume those digits once, including
 // the non-space checksum. Unusual columns, touching fields, trailers and
 // malformed rows always go through the original decoder with its diagnostics.
 static bool ReadI4(string text,int pos,ref int sum,out int value){
  value=0;
  if(text[pos]!=' ')return false;
  // The caller already checked all four columns. Accept exactly
  // [spaces][optional sign][digits] with a mandatory leading space.
  int a=text[pos+1],b=text[pos+2],c=text[pos+3];
  if((uint)(c-'0')>9)return false;
  int v=c-'0';
  if((uint)(b-'0')<=9){
   v+=10*(b-'0');sum+=b+c;
   if(a==' '){value=v;return true;}
   if((uint)(a-'0')<=9)v+=100*(a-'0');
   else if(a=='-')v=-v;
   else if(a!='+')return false;
   sum+=a;
  }else{
   if(a!=' ')return false;
   if(b=='-')v=-v;
   else if(b!=' '&&b!='+')return false;
   sum+=b==' '?c:b+c;
  }
  value=v;return true;
 }
 static readonly double[] HklDecimalDivisors={1,10,100,1000,10000,100000,1000000,10000000};
 static bool ReadF8(string text,int pos,ref int sum,out double value){
  value=0;
  if(text[pos]!=' ')return false;
  int end=pos+8;pos++;
  while(pos<end&&text[pos]==' ')pos++;
  if(pos==end)return false;
  bool neg=text[pos]=='-';
  if(neg||text[pos]=='+')sum+=text[pos++];
  // Most 2F8 measurements have exactly two fractional digits.
  // Only commit a complete token; malformed fields use the serial fallback.
  if(pos<=end-3&&text[end-3]=='.'){
   int a=text[end-2],b=text[end-1],whole=0;
   if((uint)(a-'0')>9||(uint)(b-'0')>9)return false;
   for(;pos<end-3;pos++){
    int c=text[pos];if((uint)(c-'0')>9)return false;
    whole=whole*10+c-'0';sum+=c;
   }
   sum+='.'+a+b;
   int digits=whole*100+10*(a-'0')+b-'0';
   value=(neg?-(double)digits:(double)digits)/100.0;
   return true;
  }
  int first=pos,mant=0,dot=-1;
  for(;pos<end;pos++){
   int c=text[pos];
   if((uint)(c-'0')<=9)mant=mant*10+c-'0';
   else if(c=='.'&&dot<0)dot=pos;
   else return false;
   sum+=c;
  }
  if(first==end||(dot==first&&first==end-1))return false;
  // As in ParseSpanDouble, convert the exact integer first and then divide.
  // Sign is applied after conversion to preserve negative zero.
  double x=neg?-(double)mant:(double)mant;
  value=dot<0?x:x/HklDecimalDivisors[end-dot-1];
  return true;
 }
 static bool TrySimpleHkl(string text,int start,int len,out RawHklRow row,out int end,out int sum){
  row=new RawHklRow();sum=0;end=start;
  if(len-start<28)return false;
  int e=start+28;
  if(e<len&&text[e]!='\n'&&text[e]!='\r'){
   if(len-e<4||(len-e>4&&text[e+4]!='\n'&&text[e+4]!='\r')||
      !ReadI4(text,e,ref sum,out row.BatchM))return false;
   row.HasBatchM=true;e+=4;
  }
  if(!ReadI4(text,start,ref sum,out row.H)||!ReadI4(text,start+4,ref sum,out row.K)||
     !ReadI4(text,start+8,ref sum,out row.L)||!ReadF8(text,start+12,ref sum,out row.Intensity)||
     !ReadF8(text,start+20,ref sum,out row.Sigma))return false;
  end=e;return true;
 }
 // Private temporary row buffers only. No model references or returned
 // cache arrays are pooled. Thread-local ownership ends after all parts
 // are copied in source order. Bound scratch even for irregular records.
 [ThreadStatic] static List<RawHklRow>[] partScratch;
 HklPart DecodeHklPart(int start,int len,List<RawHklRow>[] buffers,int slot){
     var part=new HklPart{Start=start,End=start};
     var rows=buffers==null?null:buffers[slot];
     if(rows==null)rows=new List<RawHklRow>(Math.Max(16,(len-start)/28));
     else rows.Clear();
     long csumAcc=0;
     int line=0,pos=start,extraLayout=0,signedBatches=0;
     int[] tokStart=new int[8],tokEnd=new int[8];
     int minH=int.MaxValue,maxH=int.MinValue,minK=int.MaxValue,maxK=int.MinValue,minL=int.MaxValue,maxL=int.MinValue;
     while(pos<len){
       int lineStart=pos;
       // The token pass also finds the line end and computes the archive
       // checksum. A CIF trailer or blank line is never committed to it.
       int tc=0,rowSum,lineEnd;RawHklRow fast;
       string text=HklRawText;
       bool simple=TrySimpleHkl(text,lineStart,len,out fast,out lineEnd,out rowSum);
       if(simple)pos=lineEnd;
       else{
        rowSum=0;
        while(pos<len){
          char ch=text[pos];
          if(ch<=' '){if(ch=='\n'||ch=='\r')break;if(ch<32&&ch!='\t')part.SafeForCif=false;pos++;continue;}
          int ts=pos;
          do{if(ch<=126)rowSum+=ch;else part.SafeForCif=false;}while(++pos<len&&(ch=text[pos])>' ');
          if(tc<8){tokStart[tc]=ts;tokEnd[tc]=pos;}
          tc++;
        }
        lineEnd=pos;
       }
       if(pos<len&&text[pos]=='\r')pos++;
       if(pos<len&&text[pos]=='\n')pos++;
       line++;
       if(!simple&&tc==0)continue;
       if(!simple&&HklRawText[tokStart[0]]=='_'){pos=lineStart;part.Stopped=true;break;}
       try{
         int h,k,l,batchM=0;bool hasBatchM=false;double intensity,sigma;
         int layout=0;
         if(simple){
          h=fast.H;k=fast.K;l=fast.L;batchM=fast.BatchM;hasBatchM=fast.HasBatchM;
          intensity=fast.Intensity;sigma=fast.Sigma;
         }else{
          int width=lineEnd-lineStart;
          if(!IsHklf5&&(((width==46||width==80||width==62||width==65||width==113)&&(tc>6||extraLayout!=0))||(width==38&&HklRawText[lineStart+28]==' '&&HklRawText[lineStart+29]==' '&&HklRawText[lineStart+30]==' '&&HklRawText[lineStart+31]==' ')))
           layout=HklExtraLayout(HklRawText,lineStart,lineEnd);
          if(layout!=0){
           if(rows.Count==0)extraLayout=layout;
           if(layout!=extraLayout)throw new FormatException("Mixed numeric suffix layouts");

          }
          // If Fo2 and sigma run into one another in the two F8 fields,
          // the batch number is not sigma. A pair of decimal points plus
          // the column boundaries discriminate this from free-format data.
          bool joined=width==32&&tc==5&&tokStart[3]<lineStart+20&&tokEnd[3]==lineStart+28&&tokStart[4]>=lineStart+28&&
            HklRawText.IndexOf('.',tokStart[3],lineStart+20-tokStart[3])>=0&&HklRawText.IndexOf('.',lineStart+20,8)>=0;
          if(layout==0&&!joined&&(tc==5||tc==6)&&IsPureSpanInt(HklRawText,tokStart[0],tokEnd[0])&&IsPureSpanInt(HklRawText,tokStart[1],tokEnd[1])&&IsPureSpanInt(HklRawText,tokStart[2],tokEnd[2])){
            if(width>=27&&width<=32&&tokEnd[1]<=lineStart+8&&tokStart[2]<lineStart+12&&tokEnd[2]>lineStart+12){
              if(part.Misaligned==0)part.Misaligned=line;
            }
            h=ParseSpanInt(HklRawText,tokStart[0],tokEnd[0]);
            k=ParseSpanInt(HklRawText,tokStart[1],tokEnd[1]);
            l=ParseSpanInt(HklRawText,tokStart[2],tokEnd[2]);
            intensity=ParseSpanDouble(HklRawText,tokStart[3],tokEnd[3]);
            sigma=ParseSpanDouble(HklRawText,tokStart[4],tokEnd[4]);
            if(tc==6){batchM=ParseSpanInt(HklRawText,tokStart[5],tokEnd[5]);hasBatchM=true;}
          }else if(lineEnd-lineStart>=28){
            h=ParseSpanInt(HklRawText,lineStart,lineStart+4);
            k=ParseSpanInt(HklRawText,lineStart+4,lineStart+8);
            l=ParseSpanInt(HklRawText,lineStart+8,lineStart+12);
            intensity=ParseSpanDouble(HklRawText,lineStart+12,lineStart+20);
            sigma=ParseSpanDouble(HklRawText,lineStart+20,lineStart+28);
            if(lineEnd-lineStart>28&&(layout==0||layout==80||layout==46)){
              int ep=lineStart+28;while(ep<lineEnd&&HklRawText[ep]<=' ')ep++;
              if(ep<lineEnd){
                int mend=Math.Min(lineEnd,lineStart+32);
                int tp=mend;while(tp<lineEnd&&HklRawText[tp]<=' ')tp++;
                if(tp<lineEnd&&layout!=80&&layout!=46)throw new Exception("Unexpected extra fields after HKLF batch/twin column");
                batchM=ParseSpanInt(HklRawText,lineStart+28,mend);
                hasBatchM=true;
              }
            }
          }else throw new Exception("Expected h k l Fo2 sigma [m]");
         }
         part.Include(HklRawText,lineStart,lineEnd);
         csumAcc+=rowSum;
         if(h==0&&k==0&&l==0){part.Stopped=true;break;}
         if(extraLayout>0&&layout!=extraLayout)throw new FormatException("Missing numeric integration columns");
         if(sigma<0)throw new Exception("sigma must be positive");
         if(!IsHklf5&&hasBatchM&&batchM<0)signedBatches++;
         if(sigma<=1e-5)sigma=0.1;
         if(h<minH)minH=h;if(h>maxH)maxH=h;
         if(k<minK)minK=k;if(k>maxK)maxK=k;
         if(l<minL)minL=l;if(l>maxL)maxL=l;
         rows.Add(new RawHklRow{H=h,K=k,L=l,Intensity=intensity,Sigma=sigma,Line=line,BatchM=batchM,HasBatchM=hasBatchM});
       }catch(Exception e){throw new Exception("HKL line "+line+": "+e.Message);}
     }
     if(buffers!=null&&rows.Capacity<=16384)buffers[slot]=rows;
     part.Rows=rows;part.Pos=pos;part.Lines=line;part.Layout=extraLayout;part.Signed=signedBatches;
     part.MinH=minH;part.MaxH=maxH;part.MinK=minK;part.MaxK=maxK;part.MinL=minL;part.MaxL=maxL;part.Sum=csumAcc;
     return part;
 }
 RawHklRow[] ReadHklParts(out int pos,out int extraLayout,out int signedBatches,out int misaligned){
  int len=HklRawText.Length;
  // Bound each parallel task to at least about 1500 fixed-width records.
  int count=Math.Max(1,Math.Min(Math.Min(16,Environment.ProcessorCount),len/49152));
  var parts=new HklPart[count];
  List<RawHklRow>[] buffers=null;
  if(WorkerInput){
   buffers=partScratch??new List<RawHklRow>[16];
   partScratch=null;
  }
  if(count>1){
   var split=new int[count+1];split[count]=len;
   for(int j=1;j<count;j++){
    int m=Math.Max(split[j-1],(int)((long)j*len/count));
    while(m<len&&HklRawText[m-1]!='\n')m++;
    split[j]=m;
   }
   try{
    System.Threading.Tasks.Parallel.For(0,count,j=>{parts[j]=DecodeHklPart(split[j],split[j+1],buffers,j);});
    for(int j=0;j<count;j++){
     if(parts[j].Layout!=0){count=1;break;}
     if(parts[j].Stopped){count=j+1;break;}
    }
   }catch(AggregateException){count=1;} // Reproduce serial error order and line number.
  }
  if(count==1)parts[0]=DecodeHklPart(0,len,buffers,0);
  pos=parts[count-1].Pos;extraLayout=parts[0].Layout;signedBatches=0;misaligned=0;
  int n=0,line=0,minH=int.MaxValue,maxH=int.MinValue,minK=int.MaxValue,maxK=int.MinValue,minL=int.MaxValue,maxL=int.MinValue;
  long sum=0;
  int archiveEnd=0;bool safeForCif=true;
  StringBuilder sb=null;
  for(int j=0;j<count;j++){
   var x=parts[j];
   n+=x.Rows.Count;safeForCif&=x.SafeForCif;
   if(misaligned==0&&x.Misaligned!=0)misaligned=line+x.Misaligned;
   line+=x.Lines;
   signedBatches+=x.Signed;
   minH=Math.Min(minH,x.MinH);maxH=Math.Max(maxH,x.MaxH);
   minK=Math.Min(minK,x.MinK);maxK=Math.Max(maxK,x.MaxK);
   minL=Math.Min(minL,x.MinL);maxL=Math.Max(maxL,x.MaxL);
   sum+=x.Sum;
   if(x.End==x.Start)continue;
   if(sb==null&&x.Archive==null&&(x.Start==0||archiveEnd>0&&x.Start==archiveEnd+1&&HklRawText[archiveEnd]=='\n')){
    archiveEnd=x.End;continue;
   }
   if(sb==null){sb=new StringBuilder(len);sb.Append(HklRawText,0,archiveEnd);}
   if(sb.Length>0)sb.Append('\n');
   if(x.Archive!=null)sb.Append(x.Archive.ToString());
   else sb.Append(HklRawText,x.Start,x.End-x.Start);
  }
  var rows=new RawHklRow[n];
  int dst=0;line=0;
  for(int j=0;j<count;j++){
   var x=parts[j];
   x.Rows.CopyTo(rows,dst);
   int end=dst+x.Rows.Count;
   if(line!=0)for(int i=dst;i<end;i++)rows[i].Line+=line;
   dst=end;line+=x.Lines;
  }
  if(misaligned!=0)Notices.Add("WARNING: HKL line "+misaligned+" has an index crossing column 12. Using whitespace-delimited values. Check consistency with fixed-format readers.");
  if(extraLayout>0)NoticeIntegrationColumns(extraLayout);
  if(signedBatches!=0)ValidateSignedBatches(rows);
  HklArchiveText=sb==null?HklRawText.Substring(0,archiveEnd):sb.ToString();
  CheckedHklArchive=safeForCif?HklArchiveText:null;
  HklArchiveChecksum=(int)((((sum%714025L)*1366L+150889L)%714025L)%100000L);
  RawReflectionLimits=n>0?new[]{minH,maxH,minK,maxK,minL,maxL}:null;
  if(buffers!=null)partScratch=buffers;
  return rows;
 }
}
}
