# Keep reliable differences. Variables: lo, hi (depth), x (name of the X), sex.
# A male has one X, so one-copy calls there are errors, except in the first ~10 Mb, which pairs with the Y.
BEGIN{FS=OFS="\t"}
{gsub(/\|/,"/",$5);split($5,g,"/");n=split($7,a,",");s=0;for(i=1;i<=n;i++)s+=a[i]
 if($8<30||$6<lo||$6>hi||!s||g[1]==".")next
 if(g[1]==g[2]){if(a[g[1]+1]/s<.85)next}
 else{if($1==x&&sex=="M"&&$2>10000000)next;if(a[g[1]+1]/s<.2||a[g[2]+1]/s<.2)next}
 $3=toupper($3);$4=toupper($4);print}
