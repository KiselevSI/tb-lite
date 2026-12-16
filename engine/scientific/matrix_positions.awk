NR==1{
  for(i=1;i<=NF;i++){ idx[$i]=i }
  cp=idx["ANN[*].CDS_POS"]; cl=idx["ANN[*].CDS_LEN"];
  ap=idx["ANN[*].AA_POS"]; al=idx["ANN[*].AA_LEN"];
  keep_cnt=0
  for(i=1;i<=NF;i++){
    if(i==cl || i==al) continue
    keep[++keep_cnt]=i
  }
  out=$(keep[1])
  for(k=2;k<=keep_cnt;k++){ out=out OFS $(keep[k]) }
  print out
  next
}
{
  if(cp && cl){
    n1=split($(cp),pa,","); n2=split($(cl),pl,",")
    n=(n1>n2?n1:n2); res=""
    for(i=1;i<=n;i++){
      pv=pa[i]; lv=pl[i]
      if(pv=="" || pv=="." || pv=="-1" || lv=="" || lv=="."){v="."} else {v=pv "/" lv}
      res=(res=="" ? v : res "," v)
    }
    $(cp)=res
  }
  if(ap && al){
    n1=split($(ap),pa,","); n2=split($(al),pl,",")
    n=(n1>n2?n1:n2); res=""
    for(i=1;i<=n;i++){
      pv=pa[i]; lv=pl[i]
      if(pv=="" || pv=="." || pv=="-1" || lv=="" || lv=="."){v="."} else {v=pv "/" lv}
      res=(res=="" ? v : res "," v)
    }
    $(ap)=res
  }
  out=$(keep[1])
  for(k=2;k<=keep_cnt;k++){ out=out OFS $(keep[k]) }
  print out
}
