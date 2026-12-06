\\ Run this file with the certificate as the current directory.
read("certificates/arithmetic/principal.gp");
F0=-4011251136440464217886807937-3817427953022572466781808*x-2941748803110430645561*x^2+340009153735680000*x^3;
lc=pollead(F0);beta=(980582934370143548520-Mod(x,f))/lc;
fracI=idealadd(nf,1,beta);
ck(subst(F0,x,beta)==0 && poldisc(F0)==nf.disc && content(F0)==1,"binary cubic in the point field");
ck(idealnorm(nf,fracI)==1/lc && #nfcertify(nf)==0,"fractional norm and maximal order");
\\ At every leading-coefficient prime the local finite residues have full
\\ degree, the pairs are distinct, and the infinite residue is simple as a label.
oddI=List();namesAt(p)={my(de=idealprimedec(nf,p),ss=List(),vr,name,r0,polr);
 for(i=1,#de,vr=idealval(nf,beta,de[i]);if(vr<0,ck(de[i][4]==1,"degree at infinity");name=p;if(vr%2,listput(oddI,p)),
 r0=nfmodpr(nf,beta,nfmodprinit(nf,de[i]));polr=minpoly(r0);ck(poldegree(polr)==de[i][4],"residue generates residue field");name=if(de[i][4]==1,lift(polcoef(r0.pol,0)),Vec(lift(polr))));
 if(de[i][4]==1,my(red=Mod(1,p)*F0,mu=0);if(name==p,mu=3-poldegree(red),while(red%(x-Mod(name,p))==0,red=red\(x-Mod(name,p));mu++));ck(mu==de[i][3],"projective root multiplicity"));listput(ss,name));
 ck(#Set(Vec(ss))==#ss,"distinct projective prime labels");};
facC=factor(lc); for(i=1,matsize(facC)[1],my(p=facC[i,1],ds=idealprimedec(nf,p),neg=select(v->idealval(nf,beta,v)<0,ds));ck(#neg==1 && neg[1][4]==1 && idealval(nf,fracI,neg[1])==-facC[i,2],"full signed valuation of fixed ideal");for(j=1,#ds,ck(idealval(nf,fracI,ds[j])==min(0,idealval(nf,beta,ds[j])),"all fixed-ideal exponents")));
ck(nf.sign==[1,1],"signature");ck(ellrootno(e)==-1,"global root number");
for(i=1,matsize(factor(lc))[1],namesAt(factor(lc)[i,1]));
ck(Set(Vec(oddI))==[2,13,17,23,31,43],"odd valuations of the fixed fractional ideal");
\\ Check every local matrix in the same field basis as the point ideals.
read("certificates/arithmetic/point_inputs.gp");
ck(alpha==vector(#XY,i,Mod(4*numerator(XY[i][1])-denominator(XY[i][1])*x,f)),"coordinates give the GP Kummer classes");
ck(ms==supportcopy,"half-ideal support matches the public input");
read("certificates/arithmetic/locals.gp");
ga=vector(#ms,j,prod(k=1,#ms[j],alpha[ms[j][k]]));
dy=idealprimedec(nf,2);rr=List();
for(j=1,#dy,my(pr=dy[j],g=idealstar(nf,idealpow(nf,pr,2*pr[3]+1),2,2).gen);for(k=1,#g,listput(rr,vector(#ga,i,(1-nfhilbert(nf,ga[i],g[k],pr))/2))));
T2=Mod(Mat(Vec(rr)~),2);
ck(matrank(T2)==1 && lift(matimage(T2~)[,1])==[1,1,0,1,1,0,1,0,0,1,1,1,0,1,0,1,0,0,1,1]~,"one dyadic condition");
KM=lift(matker(T2));chi=vector(matsize(KM)[2],i,prod(j=1,#ga,if(KM[j,i],ga[j],1)));
ck(#chi==19,"unramified basis");
frob(pr)={my(w=nfbasistoalg(nf,idealappr(nf,pr)));ck(idealval(nf,w,pr)==1,"uniformizer");vector(#chi,j,(1-nfhilbert(nf,chi[j],w,pr))/2)};
lookup(p,H0)={my(v=select(q->idealhnf(nf,q)==asmat(H0),idealprimedec(nf,p)));ck(#v==1,"specified ideal");v[1]};
read("certificates/arithmetic/expected_chars.gp");
for(i=1,#pivdata,my(pr=lookup(pivdata[i][1],pivdata[i][2]));ck(pr[4]==1 && pivdata[i][1]<67631 && frob(pr)==pivdata[i][3],"explicit small Frobenius vector"));
ck(matrank(Mod(Mat(vector(#pivdata,i,pivdata[i][3]~)),2))==19,"characters distinguish the finite span");
for(i=1,#badideals,my(pr=lookup(badideals[i][1],badideals[i][2]));ck(pr[4]==1 && vecsum(frob(pr))==0,"annihilated local ideal"));
labels=List();seen=Map();
for(i=1,#fr,for(k=1,#fr[i],my(z=fr[i][k],H0=asmat(z[2]));if(mapisdefined(seen,H0),next);my(pr=lookup(z[1],z[2]));mapput(seen,H0,1);listput(labels,[pr,frob(pr)])));
HH=matrix(#chi,#ms);
for(i=1,#ms,for(k=1,#labels,if(idealval(nf,asmat(hs[i]),labels[k][1])%2,HH[,i]+=labels[k][2]~)));
ck(lift(Mod(HH,2))==asrect(expectedH) && matrank(Mod(HH,2))==18,"19 by 20 Artin matrix of half ideals");
Mbad=Mod(Mat(Vec(globalLocRows)~),2);Svec=Mod(matrix(25,20,i,j,sum(k=1,#ms[j],ms[j][k]==i)),2)*Mod(KM,2);
Ystr=matker(Mbad*Svec);Ar=Mod(HH,2)*Mod(KM,2);Ars=Ystr~*Ar*Ystr;
ck(matsize(Mbad)==[59,25] && matrank(Mbad)==15 && matsize(Ystr)==[19,10],"strict rational subspace has dimension ten");
ck(matrank(Ars)==10 && matrank(Ars+Ars~)==10 && matrank(Ar)==18,"rank of Artin pairing on locally trivial known point classes");
print("Verified all local elliptic images, 19 class characters, 5 local ideals, and the rank-18 half-ideal Artin matrix.");
