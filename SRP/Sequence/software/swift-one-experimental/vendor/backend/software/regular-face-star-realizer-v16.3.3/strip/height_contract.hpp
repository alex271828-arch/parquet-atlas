// target is the squared closing bar evaluated on (u,h), with unit target.
// The centered jet bounds target.p + target.d0*delta0 + target.d1*delta1.
// h is the independent height variable and h.p is its expansion midpoint.
I closure_height(const J& h,const J& target){
 I box=h.value();
 if(bad || !target.smooth || !finite(target.d1) ||
    (target.d1.l<=0 && target.d1.u>=0))return box;
 I candidate=h.p+(C(1)-target.p-target.d0*delta0)/target.d1;
 if(bad || !finite(candidate)){bad=false;return box;}
 box.l=max(box.l,candidate.l);
 box.u=min(box.u,candidate.u);
 if(box.l>box.u)throw Empty{};
 return box;
}
