int main(int argc,char**argv){
 require(argc==7||argc==8,"CUTS ID PROBE_CAP BRANCH_CAP ORDER PARITY [SKIP]");
 if(argc==8)fact::skip_covered=std::stoull(argv[7]);
 fact::required_parity=std::stoi(argv[6]);require(fact::required_parity==0||fact::required_parity==1,"parity");
 uint64_t pcap=std::stoull(argv[3]),bcap=std::stoull(argv[4]);
 int mode=std::stoi(argv[5]);require(mode>=0&&mode<=2,"order");
 fact::Thin J(1,pcap,bcap,mode);
 for(uint32_t h=0;h<(1u<<23);++h)if(std::popcount(h)==12)J.holes[J.index(h)]=J.holes[J.index(kFull24^h)]=J.todo;
 std::ifstream g(argv[1]);require(g.is_open(),"cuts");uint32_t h; int count=0;
 while(g>>h){require(h<(1u<<23)&&std::popcount(h)==12,"cut");require(J.holes[J.index(h)]==1,"duplicate");J.holes[J.index(h)]=J.holes[J.index(kFull24^h)]=0;++count;}
 require(g.eof()&&count>0,"incomplete cuts file");
 bool limited=false;auto t=std::chrono::steady_clock::now();
 try{J.walk(0,0,0,12);}catch(const fact::Limit&){limited=true;}
 auto sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();int removed=1-std::popcount(J.todo);
 std::cout<<argv[2]<<" "<<(!limited&&removed==0&&J.shapes==208012?"PASS":limited?"LIMIT":"INCOMPLETE")
 <<" lanes=1 removed="<<removed<<" shapes="<<J.shapes<<" probes="<<J.probes<<" branches="<<J.branches<<" sec="<<sec<<" order="<<mode<<" cuts="<<count;
 if(removed){std::cout<<" init="<<J.fail_h<<" pairs=";for(auto q:J.fail_pairs)std::cout<<q<<',';}
 std::cout<<std::endl;
}
