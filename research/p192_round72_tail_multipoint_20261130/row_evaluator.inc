// Included inside r72 after polynomial and direct evaluator definitions.
unsigned arm=0; // bit 0: paired clipped tail; bit 1: row multipoint.
bool paired_tail(){return arm&1;}
bool row_backend(){return arm&2;}
struct Transcript {
    EVP_MD_CTX *ctx=EVP_MD_CTX_new();
    Transcript(){require(ctx&&EVP_DigestInit_ex(ctx,EVP_sha256(),nullptr)==1,"digest init");}
    ~Transcript(){EVP_MD_CTX_free(ctx);}
    Transcript(const Transcript&)=delete;
    void add(unsigned start,unsigned j,const P&v){
        std::string s=std::to_string(start)+":"+std::to_string(j)+":";
        for(const auto &c:v)s+=c.get_str()+",";
        s+='\n';require(EVP_DigestUpdate(ctx,s.data(),s.size())==1,"digest update");
    }
    std::string finish(){unsigned char d[EVP_MAX_MD_SIZE];unsigned n=0;require(EVP_DigestFinal_ex(ctx,d,&n)==1,"digest finish");std::ostringstream s;for(unsigned i=0;i<n;++i)s<<std::hex<<std::setw(2)<<std::setfill('0')<<unsigned(d[i]);return s.str();}
};
struct FlintVec {
    slong n;fmpz *p;
    explicit FlintVec(slong n):n(n),p(_fmpz_vec_init(n)){}
    ~FlintVec(){_fmpz_vec_clear(p,n);}
    FlintVec(const FlintVec&)=delete;
};
struct RowEvaluator {
    const Ops &o;const std::vector<Point> &g,&q;slong n;
    fmpz_mod_ctx_t ctx;fmpz_poly_struct **tree;FlintVec roots;
    RowEvaluator(const Ops&o,const std::vector<Point>&g,const std::vector<Point>&q):o(o),g(g),q(q),n(g.size()-1),roots(n){
        require(n>0&&g.size()==q.size(),"batch point count");
        fmpz_t p;fmpz_init(p);fmpz_set_mpz(p,o.e.f.r.p.get_mpz_t());fmpz_mod_ctx_init(ctx,p);fmpz_clear(p);
        o.m.inc("flint_context_init");
        for(slong j=0;j<n;++j){require(g[j+1].x.size()<=1&&q[j+1].x.size()<=1,"row backend requires rational babies");if(!g[j+1].x.empty())fmpz_set_mpz(roots.p+j,g[j+1].x[0].get_mpz_t());o.m.inc("flint_root_conversions");}
        tree=_fmpz_mod_poly_tree_alloc(n);_fmpz_mod_poly_tree_build(tree,roots.p,n,ctx);o.m.inc("flint_tree_builds");o.m.inc("flint_root_slots",n);
    }
    ~RowEvaluator(){_fmpz_mod_poly_tree_free(tree,n);fmpz_mod_ctx_clear(ctx);o.m.inc("flint_tree_frees");o.m.inc("flint_context_clear");}
    std::vector<P> channel(const Poly&p){
        unsigned dx=0,dy=0;for(const auto &[k,c]:p){dx=std::max(dx,k.first);dy=std::max(dy,k.second);}
        std::vector<P> result(n);
        for(int v=int(dy);v>=0;--v){
            std::vector<P> row(n,P(2));
            for(unsigned axis=0;axis<2;++axis){
                FlintVec coeff(dx+1),values(n);slong len=0;
                o.m.inc("flint_dense_coefficient_slots",dx+1);
                for(const auto &[k,c]:p)if(k.second==unsigned(v)&&c.size()>axis&&c[axis]!=0){fmpz_set_mpz(coeff.p+k.first,c[axis].get_mpz_t());len=std::max(len,slong(k.first+1));o.m.inc("flint_coefficient_conversions");}
                if(!len){o.m.inc("zero_coefficient_rows");continue;}
                _fmpz_mod_poly_evaluate_fmpz_vec_fast_precomp(values.p,coeff.p,len,tree,n,ctx);
                o.m.inc("flint_row_calls");o.m.inc("flint_row_point_outputs",n);
                for(slong j=0;j<n;++j){fmpz_get_mpz(row[j][axis].get_mpz_t(),values.p+j);o.m.inc("flint_output_conversions");}
            }
            for(slong j=0;j<n;++j){trim(row[j]);result[j]=o.add(o.mul(result[j],q[j+1].x),row[j]);}
        }return result;
    }
    std::vector<P> evaluate(const Surface&s){
        auto a=channel(s.even),b=channel(s.odd);
        for(slong j=0;j<n;++j)a[j]=o.add(a[j],o.mul(o.mul(g[j+1].y,q[j+1].y),b[j]));
        return a;
    }
};
