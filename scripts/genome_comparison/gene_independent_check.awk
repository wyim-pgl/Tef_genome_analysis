# Independent unique-best audit of DIAMOND's fixed 12-column output.
# Main threshold only: identity >=80, both inclusive spans >=70%, evalue <=1e-5.
($3+0)>=80 && ($9+0)<=1e-5 && ($6-$5+1)/$11>=0.7 && ($8-$7+1)/$12>=0.7 {
    q=$1; s=$2; b=$10+0
    if (!(q in score) || b>score[q]) {score[q]=b; target[q]=s; ties[q]=1}
    else if (b==score[q] && s!=target[q]) {ties[q]++}
}
END {
    for(q in score) if(ties[q]==1) print q "\t" target[q]
}
