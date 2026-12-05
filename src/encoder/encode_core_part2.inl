                theta=0.5f*std::atan2(float(2.0*acr),float(ael-aer));
            }else{
                const double sg=std::copysign(1.0,acr==0.0?1.0:acr);
                theta=float(std::atan2(sg*std::sqrt(std::max(aer,0.0)),std::sqrt(std::max(ael,0.0))));
            }
            const uint8_t qa=quantize_is_angle(theta); is_angle[fi][b]=qa;
            const auto axis=intensity_axis_d(qa); const double ct=axis.cosine,st=axis.sine;
            double sa=ct,sb=st;
            if(is_style==11){
                // Energy-normalized shared shape.  Normalize each channel by its
                // own band RMS, align correlation sign, then renormalize the
                // merged shape to total band energy.  The transmitted projective
                // angle still carries the L/R energy ratio.
                const double sg=std::copysign(1.0,cr==0.0?1.0:cr);
                const double il=1.0/std::sqrt(std::max(el,tiny_is));
                const double ir=1.0/std::sqrt(std::max(er,tiny_is));
                const double e0=std::max(2.0+2.0*sg*cr*il*ir,tiny_is);
                const double g=std::sqrt(std::max(T,0.0)/e0);
                sa=g*il; sb=sg*g*ir;
            }else if(is_style==5||is_style==6||is_style==10){
                const double sg=std::copysign(1.0,st==0.0?1.0:st);
                const double ez=std::max(el+er+2.0*sg*cr,tiny_is);
                const double g=std::sqrt(std::max(T,0.0)/ez); sa=g;sb=sg*g;
            }else if(is_style==7){
                const double sg=std::copysign(1.0,st==0.0?1.0:st);
                if(el>=er){const double g=std::sqrt(std::max(T,0.0)/std::max(el,tiny_is));sa=g;sb=0.0;}
                else{const double g=std::sqrt(std::max(T,0.0)/std::max(er,tiny_is));sa=0.0;sb=sg*g;}
            }else if(is_style==8){
                const double kept=std::max(ct*ct*el+st*st*er+2.0*ct*st*cr,tiny_is);
                const double g=std::sqrt(std::max(T,0.0)/kept);sa=g*ct;sb=g*st;
            }
            is_src_l[fi][b]=float(sa);is_src_r[fi][b]=float(sb);
            const double Ezz=sa*sa*el+sb*sb*er+2.0*sa*sb*cr;
            const double xdot=ct*(sa*el+sb*cr)+st*(sa*cr+sb*er);
            const double lost=std::max(0.0,T+Ezz-2.0*xdot);
            const size_t ci=fi*ERB_BANDS+b;
            const int sk=int(delta_scale[ci]),oct=sk>>4,frac=sk&15;
            const double delta=std::ldexp(qbase*double(LX_DELTA_FRAC16[frac]),oct);
            const auto&ed=edges_for(plan[fi].block); const int lo=ed[b],hi=ed[b+1],n=hi-lo;
            const double mask=std::max(double(statMask[fi][b]),tiny_is);
            const double qsave=double(n)*delta*delta/12.0;
            // Rank-1 irreducible stereo loss: the second eigenvalue of the
            // physical L/R covariance.  This is basis invariant and is the
            // minimum energy any one-dimensional stereo representation must discard.
            if(!is_metric24_fast){
            const double disc=std::sqrt(std::max(0.0,(el-er)*(el-er)+4.0*cr*cr));
            const double lambda2=0.5*std::max(0.0,T-disc);
            rank2_l2+=lambda2; rank2_mask+=lambda2/mask;
            rank2_excess_mask+=std::max(0.0,lambda2-qsave)/mask;
            rank2_all_below_q = rank2_all_below_q && (lambda2<=qsave);
            // Expected full-stereo quantization noise projected onto the second
            // covariance eigenvector.  This is the relevant water level for
            // deciding whether rank-1 stereo actually discards information that
            // R332 full stereo would have preserved.
            const double phi=0.5*std::atan2(2.0*cr,el-er);
            const double sp=std::sin(phi),cp=std::cos(phi);
            double qL=qsave,qR=qsave;
            if(modes[fi]==uint8_t(StereoMode::LR)){ const double gg=is_full_lr_gain[size_t(b)]; qL=qsave*gg*gg; qR=qsave/(gg*gg); }
            const double q2=sp*sp*qL+cp*cp*qR;
            rank2_axis_excess_mask += std::max(0.0,lambda2-q2)/mask;
            rank2_axis_q_mask += q2/mask;
            rank2_all_below_axis_q = rank2_all_below_axis_q && (lambda2<=q2);
            }
            struct_l2+=lost; qsave_l2+=qsave; struct_mask+=lost/mask; qsave_mask+=qsave/mask;
            norm_struct+=lost/std::max(T,tiny_is); norm_qsave+=qsave/std::max(T,tiny_is);
            const bool smode=modes[fi]!=0;
            const double l1full=double(smode?statL1MS[fi][b]:statL1LR[fi][b]);
            double l1z=0.0;
            const float*pl=cL.data()+plan[fi].coeff_off; const float*pr=cR.data()+plan[fi].coeff_off;
            double efull=0.0,eis=0.0,eold=0.0,efL=0.0,efR=0.0,eiL=0.0,eiR=0.0;
            for(int i=lo;i<hi;++i){
                const double L=pl[i],R=pr[i],z=sa*L+sb*R;if(!is_metric24_fast)l1z+=std::abs(z);
                if(is_metric==5 || is_metric==7 || is_metric==8 || is_metric==9 || is_metric==10 || is_metric==11 || is_metric==13 || is_metric==14 || is_metric==15 || is_metric==22 || is_metric==23 || is_metric==24 || is_metric==25){
                    if((is_metric==8 || is_metric==9 || is_metric==10 || is_metric==11 || is_metric==13 || is_metric==14 || is_metric==15 || is_metric==22 || is_metric==23 || is_metric==24 || is_metric==25) && !smode){
                        const double g=is_full_lr_gain[size_t(b)],dL=delta*g,dR=delta/g;
                        const double qLi=std::nearbyint(L/dL),qRi=std::nearbyint(R/dR);
                        const double Lq=qLi*dL,Rq=qRi*dR;
                        if(is_metric==23 || is_metric==25) int_rate_full += shadow_signed_integer_bits(qLi)+shadow_signed_integer_bits(qRi);
                        const double dfl=L-Lq,dfr=R-Rq; if(!is_metric24_fast){efL+=dfl*dfl;efR+=dfr*dfr;}
                        efull+=dfl*dfl+dfr*dfr;
                        if(is_metric==24 || is_metric==25){ const double Lo=std::nearbyint(L/delta)*delta,Ro=std::nearbyint(R/delta)*delta; eold+=(L-Lo)*(L-Lo)+(R-Ro)*(R-Ro); }
                    }else{
                        const double A=smode?(L+R)*double(INV_SQRT2):L;
                        const double B=smode?(L-R)*double(INV_SQRT2):R;
                        const double qAi=std::nearbyint(A/delta),qBi=std::nearbyint(B/delta);
                        const double Aq=qAi*delta,Bq=qBi*delta;
                        if(is_metric==23 || is_metric==25) int_rate_full += shadow_signed_integer_bits(qAi)+shadow_signed_integer_bits(qBi);
                        if(smode){ const double Lq=(Aq+Bq)*double(INV_SQRT2),Rq=(Aq-Bq)*double(INV_SQRT2); const double dfl=L-Lq,dfr=R-Rq;if(!is_metric24_fast){efL+=dfl*dfl;efR+=dfr*dfr;} }
                        else { const double dfl=L-Aq,dfr=R-Bq;if(!is_metric24_fast){efL+=dfl*dfl;efR+=dfr*dfr;} }
                        efull+=(A-Aq)*(A-Aq)+(B-Bq)*(B-Bq);
                    }
                    const double qzi=std::nearbyint(z/delta),zq=qzi*delta;
                    if(is_metric==23 || is_metric==25) int_rate_is += shadow_signed_integer_bits(qzi);
                    const double dl=L-ct*zq,dr=R-st*zq;if(!is_metric24_fast){eiL+=dl*dl;eiR+=dr*dr;}eis+=dl*dl+dr*dr;
                }
            }
            if(!is_metric24_fast){
            if((is_metric==8 || is_metric==9 || is_metric==10 || is_metric==11 || is_metric==13 || is_metric==14 || is_metric==15 || is_metric==22 || is_metric==23 || is_metric==24 || is_metric==25) && !smode){
                const double g=is_full_lr_gain[size_t(b)]; double l1eff=0.0;
                for(int i=lo;i<hi;++i) l1eff+=std::abs(double(pl[i])/g)+std::abs(double(pr[i])*g);
                rate_full += double(2*n)*qlap_entropy_pc(l1eff,2*n,delta);
            }else rate_full += double(2*n)*qlap_entropy_pc(l1full,2*n,delta);
            rate_is   += double(n)*qlap_entropy_pc(l1z,n,delta);
            if(is_metric==5 || is_metric==7 || is_metric==8 || is_metric==9 || is_metric==10 || is_metric==11 || is_metric==13 || is_metric==14 || is_metric==15 || is_metric==22 || is_metric==23 || is_metric==24 || is_metric==25){exact_full_mask+=efull/mask;exact_is_mask+=eis/mask;}
            if(is_metric==24 || is_metric==25) exact_oldfull_mask += (smode?efull:eold)/mask;
            if(is_metric==22){
                double qL=qsave,qR=qsave; if(!smode){const double gg=is_full_lr_gain[size_t(b)];qL=qsave*gg*gg;qR=qsave/(gg*gg);}
                const double dLden=std::max(el+qL,tiny_is),dRden=std::max(er+qR,tiny_is);
                rel_full += efL/dLden + efR/dRden;
                rel_is   += eiL/dLden + eiR/dRden;
                rel_lambda_num += qL/dLden + qR/dRden;
            }
            if(is_metric==11 && !smode){ const double g=is_full_lr_gain[size_t(b)]; lambda_num += double(n)*(delta*delta/12.0)*(g*g+1.0/(g*g))/mask; }
            else lambda_num += double(2*n)*(delta*delta/12.0)/mask;
            lambda_den += double(2*n);
            }
        }
        bool enable=false;
        if(is_cfg==2 && is_metric24_fast){
            const bool base_ok=(struct_mask<=is_qratio*qsave_mask);
            const bool lr=modes[fi]==uint8_t(StereoMode::LR);
            const bool flipped=(exact_oldfull_mask>=exact_is_mask)&&(exact_full_mask<exact_is_mask);
            enable=base_ok && !(lr&&flipped);
        }else{
        const double side_bits=double(is_code_count_cfg()*is_bits);
        const double rate_save=rate_full-rate_is-side_bits;
        // Global marginal RD pool: IS savings are returned to Fast-FBR, not
        // confined to the HF bands.  Estimate the frame's current water level
        // from all coded ERBs using the actual R332 stereo cell geometry.
        double global_lambda_num=0.0,global_lambda_den=0.0;
        {
            const auto& ged=edges_for(plan[fi].block);
            const bool gsmode=modes[fi]!=0;
            for(int gb=0;gb<ERB_BANDS;++gb){
                const size_t gci=fi*ERB_BANDS+size_t(gb);
                const int gsk=int(delta_scale[gci]),goct=gsk>>4,gfrac=gsk&15;
                const double gd=std::ldexp(qbase*double(LX_DELTA_FRAC16[gfrac]),goct);
                const int gn=ged[gb+1]-ged[gb];
                const double gm=std::max(double(statMask[fi][gb]),tiny_is);
                double qsum=2.0*double(gn)*gd*gd/12.0;
                if(!gsmode){
                    const double gg=is_full_lr_gain[size_t(gb)];
                    qsum=double(gn)*gd*gd*(gg*gg+1.0/(gg*gg))/12.0;
                }
                global_lambda_num += qsum/gm;
                global_lambda_den += double(2*gn);
            }
        }
        // Exact finite-rate high-resolution RD gain for redistributing the
        // symbols saved by rank-1 stereo over the same weighted coefficient pool.
        // D(R) \propto 2^(-2R/N), so unlike the old tangent lambda*dR this remains
        // valid for large IS rate jumps and needs no empirical safety factor.
        const double rd_gain=(rate_save>0.0 && lambda_den>0.0)
            ? lambda_num*(1.0-std::exp2(-2.0*rate_save/lambda_den)) : 0.0;
        const double rd_gain_global=(rate_save>0.0 && global_lambda_den>0.0)
            ? global_lambda_num*(1.0-std::exp2(-2.0*rate_save/global_lambda_den)) : 0.0;
        const double rd_gain_rel=(rate_save>0.0 && lambda_den>0.0)
            ? rel_lambda_num*(1.0-std::exp2(-2.0*rate_save/lambda_den)) : 0.0;
        const double int_rate_save=int_rate_full-int_rate_is-side_bits;
        const double rd_gain_int=(int_rate_save>0.0 && lambda_den>0.0)
            ? lambda_num*(1.0-std::exp2(-2.0*int_rate_save/lambda_den)) : 0.0;
        if(is_cfg==1) enable=true;
        else if(is_cfg==3){
            // Current Opus CELT intensity-band hysteresis: at >=134 kb/s equiv.
            // the result is the off/end state.  At our 160 kb/s benchmark this
            // branch is therefore an exact no-IS reference control.
            enable = fbr_physical_kbps>0.0 && fbr_physical_kbps<134.0;
        }else if(is_cfg==2){
            switch(is_metric){
                case 1: enable=struct_l2<=is_qratio*qsave_l2;break;
                case 2: enable=struct_mask<=is_qratio*qsave_mask;break;
                case 3: enable=norm_struct<=is_qratio*norm_qsave;break;
                case 4: enable=(rate_save>0.0)&&((struct_mask-qsave_mask)<=rd_gain);break;
                case 5: enable=(rate_save>0.0)&&(exact_is_mask<=exact_full_mask);break;
                case 6: enable=(norm_struct<=norm_qsave)&&(struct_mask<=qsave_mask);break;
                case 7: enable=(rate_save>0.0)&&((exact_is_mask-exact_full_mask)<=rd_gain);break;
                case 8: enable=(rate_save>0.0)&&((exact_is_mask-exact_full_mask)<=rd_gain);break;
                case 9: enable=(struct_mask<=is_qratio*qsave_mask)&&(rate_save>0.0)&&((exact_is_mask-exact_full_mask)<=rd_gain);break;
                case 10:{ const bool base_ok=(struct_mask<=is_qratio*qsave_mask); enable=(modes[fi]!=uint8_t(StereoMode::LR))?base_ok:(base_ok&&(rate_save>0.0)&&((exact_is_mask-exact_full_mask)<=rd_gain)); }break;
                case 11:{ const bool base_ok=(struct_mask<=is_qratio*qsave_mask); enable=(modes[fi]!=uint8_t(StereoMode::LR))?base_ok:(base_ok&&(rate_save>0.0)&&((exact_is_mask-exact_full_mask)<=rd_gain)); }break;
                // 12: Gaussian reverse-waterfilling admissibility.  A rank-1
                // model may drop the second stereo eigenmode only if its total
                // irreducible energy lies below the existing quantizer floor.
                case 12: enable=(rate_save>0.0)&&(rank2_l2<=qsave_l2); break;
                // 13: Exact R332 full-stereo distortion versus the *best possible*
                // rank-1 distortion, with finite-rate credit for the saved symbols.
                case 13: enable=(rate_save>0.0)&&((rank2_mask-exact_full_mask)<=rd_gain); break;
                // 14: Preserve the old masking admissibility, then require the
                // basis-invariant rank-1 floor to be RD-profitable on L/R frames.
                case 14:{ const bool base_ok=(struct_mask<=is_qratio*qsave_mask); enable=(modes[fi]!=uint8_t(StereoMode::LR))?base_ok:(base_ok&&(rate_save>0.0)&&((rank2_mask-exact_full_mask)<=rd_gain)); }break;
                // 15: Strict reverse-waterfilling: every eligible HF band must
                // have its second eigenmode below that band's quantizer noise floor.
                case 15: enable=(rate_save>0.0)&&rank2_all_below_q; break;
                // 16: R332-aware reverse-waterfilling.  Only the second-mode
                // energy above the full-stereo quantization water level counts
                // as an IS penalty; saved bits may repay exactly that excess.
                case 16:{ const bool base_ok=(struct_mask<=is_qratio*qsave_mask); enable=(modes[fi]!=uint8_t(StereoMode::LR))?base_ok:(base_ok&&(rate_save>0.0)&&(rank2_axis_excess_mask<=rd_gain)); }break;
                // 17: strict per-band form of the same criterion (diagnostic).
                case 17:{ const bool base_ok=(struct_mask<=is_qratio*qsave_mask); enable=(modes[fi]!=uint8_t(StereoMode::LR))?base_ok:(base_ok&&(rate_save>0.0)&&rank2_all_below_axis_q); }break;
                // 18: pooled perceptual reverse-waterfilling across the IS bands.
                case 18:{ const bool base_ok=(struct_mask<=is_qratio*qsave_mask); enable=(modes[fi]!=uint8_t(StereoMode::LR))?base_ok:(base_ok&&(rate_save>0.0)&&(rank2_mask<=rank2_axis_q_mask)); }break;
                // 19: allow rank-1 only when its excess second-mode loss is no
                // larger than the distortion already present in full R332 stereo.
                case 19:{ const bool base_ok=(struct_mask<=is_qratio*qsave_mask); enable=(modes[fi]!=uint8_t(StereoMode::LR))?base_ok:(base_ok&&(rate_save>0.0)&&(rank2_axis_excess_mask<=exact_full_mask)); }break;
                // 20: same comparison against the analytical full quantizer floor.
                case 20:{ const bool base_ok=(struct_mask<=is_qratio*qsave_mask); enable=(modes[fi]!=uint8_t(StereoMode::LR))?base_ok:(base_ok&&(rate_save>0.0)&&(rank2_axis_excess_mask<=qsave_mask)); }break;
                // 21: true R332 Lagrangian selector.  Full-vs-IS distortion is
                // local, but the saved rate is valued at the frame-global FBR
                // water level because those bits are redistributed globally.
                case 21:{ const bool base_ok=(struct_mask<=is_qratio*qsave_mask); enable=(modes[fi]!=uint8_t(StereoMode::LR))?base_ok:(base_ok&&(rate_save>0.0)&&((exact_is_mask-exact_full_mask)<=rd_gain_global)); }break;
                // 22: channel-relative R332 distortion.  Each physical channel is
                // normalized by its source energy plus its actual full-stereo
                // quantizer floor, so a quiet channel cannot be sacrificed for free.
                case 22:{ const bool base_ok=(struct_mask<=is_qratio*qsave_mask); enable=(modes[fi]!=uint8_t(StereoMode::LR))?base_ok:(base_ok&&(rate_save>0.0)&&((rel_is-rel_full)<=rd_gain_rel)); }break;
                // 23: exact shadow quantizer indices + universal signed-integer
                // description length, avoiding the continuous Laplace-rate proxy.
                case 23:{ const bool base_ok=(struct_mask<=is_qratio*qsave_mask); enable=(modes[fi]!=uint8_t(StereoMode::LR))?base_ok:(base_ok&&(int_rate_save>0.0)&&((exact_is_mask-exact_full_mask)<=rd_gain_int)); }break;
                // 24: architecture-delta crossover. Preserve the old selector
                // unless True Independent L/R alone reverses the quantized
                // distortion ordering between full stereo and IS.
                case 24:{ const bool base_ok=(struct_mask<=is_qratio*qsave_mask); const bool lr=modes[fi]==uint8_t(StereoMode::LR); const bool flipped=(exact_oldfull_mask>=exact_is_mask)&&(exact_full_mask<exact_is_mask); enable=base_ok && !(lr&&flipped); }break;
                // 25: strict Pareto veto. Preserve baseline IS unless R332 full
                // L/R is simultaneously no worse in quantized distortion and
                // no more expensive under the integer shadow description length.
                case 25:{ const bool base_ok=(struct_mask<=is_qratio*qsave_mask); const bool lr=modes[fi]==uint8_t(StereoMode::LR); const bool dominated=(exact_full_mask<=exact_is_mask)&&(int_rate_full<=int_rate_is+side_bits); enable=base_ok && !(lr&&dominated); }break;
                // 26: conservative model consensus.  The validated old selector
                // is vetoed only when both independent R332 rate models reject IS.
                case 26:{
                    const bool base_ok=(struct_mask<=is_qratio*qsave_mask);
                    if(modes[fi]!=uint8_t(StereoMode::LR)) enable=base_ok;
                    else{
                        const bool lap_ok=(rate_save>0.0)&&((exact_is_mask-exact_full_mask)<=rd_gain);
                        const bool int_ok=(int_rate_save>0.0)&&((exact_is_mask-exact_full_mask)<=rd_gain_int);
                        enable=base_ok && (lap_ok||int_ok);
                    }
                }break;
            }
        }
        }
        if(enable) is_start[fi]=uint8_t(IS_FIRST_BAND);

        // VOXEL-IS suffix mode: CELT-style variable intensity start, but
        // with a VOXEL pooled shared-shape representation.  Evaluate each of
        // the four possible HF suffixes analytically and choose the admissible
        // suffix with maximum entropy saving.  No reference and no tuned threshold.
        if(is_cfg==4 && is_style==6){
            int best_start=ERB_BANDS; double best_rate_save=0.0; uint8_t best_q=0;
            for(int s0=IS_FIRST_BAND;s0<ERB_BANDS;++s0){
                double sel=0.0,ser=0.0,scr=0.0;
                for(int b=s0;b<ERB_BANDS;++b){sel+=statEL[fi][b];ser+=statER[fi][b];scr+=statCR[fi][b];}
                const double sgn=std::copysign(1.0,scr==0.0?1.0:scr);
                const float theta=float(std::atan2(sgn*std::sqrt(std::max(ser,0.0)),std::sqrt(std::max(sel,0.0))));
                const uint8_t qa=quantize_is_angle(theta);
                const auto axis=intensity_axis_d(qa); const double ct=axis.cosine,st=axis.sine;
                double sl2=0.0,ql2=0.0,smask=0.0,qmask=0.0,ns=0.0,nq=0.0,rf=0.0,ri=0.0;
                const bool smode=modes[fi]!=0;
                const auto& ed=edges_for(plan[fi].block);
                const float* pl=cL.data()+plan[fi].coeff_off; const float* pr=cR.data()+plan[fi].coeff_off;
                for(int b=s0;b<ERB_BANDS;++b){
                    const double el=statEL[fi][b],er=statER[fi][b],cr=statCR[fi][b],T=el+er;
                    const double sg=std::copysign(1.0,st==0.0?1.0:st);
                    const double ez=std::max(el+er+2.0*sg*cr,tiny_is);
                    const double g=std::sqrt(std::max(T,0.0)/ez),sa=g,sb=sg*g;
                    const double Ezz=sa*sa*el+sb*sb*er+2.0*sa*sb*cr;
                    const double xdot=ct*(sa*el+sb*cr)+st*(sa*cr+sb*er);
                    const double lost=std::max(0.0,T+Ezz-2.0*xdot);
                    const size_t ci=fi*ERB_BANDS+b; const int sk=int(delta_scale[ci]),oct=sk>>4,frac=sk&15;
                    const double delta=std::ldexp(qbase*double(LX_DELTA_FRAC16[frac]),oct);
                    const int lo=ed[b],hi=ed[b+1],n=hi-lo;
                    const double qsave=double(n)*delta*delta/12.0;
                    const double mask=std::max(double(statMask[fi][b]),tiny_is);
                    sl2+=lost; ql2+=qsave; smask+=lost/mask; qmask+=qsave/mask;
                    ns+=lost/std::max(T,tiny_is); nq+=qsave/std::max(T,tiny_is);
                    const double l1full=double(smode?statL1MS[fi][b]:statL1LR[fi][b]); double l1z=0.0;
                    for(int i=lo;i<hi;++i) l1z+=std::abs(sa*double(pl[i])+sb*double(pr[i]));
                    rf+=double(2*n)*qlap_entropy_pc(l1full,2*n,delta);
                    ri+=double(n)*qlap_entropy_pc(l1z,n,delta);
                }
                // Active suffix start requires two bits (1..4 bands) plus one
                // pooled projective angle code. Enable itself reuses ctrl bit 2.
                const double side=2.0+double(is_bits);
                const double rs=rf-ri-side;
                bool admissible=false;
                switch(is_metric){
                    case 1: admissible=sl2<=ql2; break;
                    case 2: admissible=smask<=qmask; break;
                    case 3: admissible=ns<=nq; break;
                    default: admissible=ns<=nq; break;
                }
                if(rs>best_rate_save && rs>0.0 && admissible){best_rate_save=rs;best_start=s0;best_q=qa;}
            }
            is_start[fi]=uint8_t(best_start);
            if(best_start<ERB_BANDS){
                const double st=intensity_axis_d(best_q).sine;
                for(int b=best_start;b<ERB_BANDS;++b){
                    const double el=statEL[fi][b],er=statER[fi][b],cr=statCR[fi][b],T=el+er;
                    const double sg=std::copysign(1.0,st==0.0?1.0:st);
                    const double ez=std::max(el+er+2.0*sg*cr,tiny_is);
                    const double g=std::sqrt(std::max(T,0.0)/ez);
                    is_angle[fi][b]=best_q; is_src_l[fi][b]=float(g); is_src_r[fi][b]=float(sg*g);
                }
            }
        }
    }

    // one-pass rate reservoir.  The global waterfall fixes the relative
    // RD geometry for the entire track.  A compact analytical entropy forecast
    // then assigns a cumulative physical-bit schedule to superframes. During
    // the single real quantizer/entropy pass, measured bit debt is converted
    // directly to a common future quantizer offset through dH/dlog2(Delta).
    // No coefficient is ever quantized twice.
    const int fbr_nc_mode=[](){const char* p=::lxvoxel_release_env("LX_FBR_NC_MODE");return p?std::atoi(p):2;}();
    // v0.53 (LX_TEQ_K > 0; profile: 1): temporal equalisation of the bit demand. The allocation gives every cell the
    // noise its importance allows, so a sparse, quiet passage (the intro of a song) gets few bits and shows holes. Here
    // a passage whose forecast entropy per sample (mean over +-LX_TEQ_SPAN frames) lies below LX_TEQ_THETA times the
    // track mean gets finer steps in all bands: LX_TEQ_K of the way to that level, at most LX_TEQ_MAX octaves. The
    // common scale of the track then moves the other way in the rate calibration below. Encoder only.
    {
        static const double teq_k=[](){const char* p=::lxvoxel_release_env("LX_TEQ_K");return p?std::atof(p):0.0;}();
        static const double teq_theta=[](){const char* p=::lxvoxel_release_env("LX_TEQ_THETA");return p?std::atof(p):0.9;}();
        static const double teq_max=[](){const char* p=::lxvoxel_release_env("LX_TEQ_MAX");return p?std::atof(p):1.0;}();
        static const int teq_span=[](){const char* p=::lxvoxel_release_env("LX_TEQ_SPAN");return p?std::max(0,std::atoi(p)):12;}();
        const size_t nf=plan.size();
        if(teq_k>0.0 && fbr_physical_kbps>0.0 && nf>8){
            const double base_delta=std::sqrt(12.0/double(K_LONG))*std::exp2(-double(bpc));
            std::vector<double> pH(nf+1,0.0), pS(nf+1,0.0), pK(nf+1,0.0);
            for(size_t fi=0;fi<nf;++fi){
                const auto& ed=edges_for(plan[fi].block); const bool smode=modes[fi]!=0; double Hf=0.0,Sf=0.0;
                for(int b=0;b<ERB_BANDS;++b){
                    const int n=ed[b+1]-ed[b], sk=int(delta_scale[fi*ERB_BANDS+b]);
                    const double delta=std::ldexp(base_delta*double(LX_DELTA_FRAC16[sk&15]),sk>>4);
                    const double dim=(b>=int(is_start[fi]))?double(n):2.0*double(n);
                    const double meanabs=double(smode?statL1MS[fi][b]:statL1LR[fi][b])/std::max(2.0*double(n),1.0);
                    if(!(meanabs>0.0)) continue;
                    const double d=delta/meanabs, a=std::exp(-0.5*d);
                    if(a<1e-15) continue;
                    if(a>1.0-1e-12){ Hf+=dim*std::max(0.0,std::log2(2.0*std::numbers::e*meanabs/delta)); Sf+=dim; continue; }
                    const auto hs=lx_rate::laplace_hs_interior(d,a);
                    Hf+=dim*std::max(hs.H,0.0); Sf+=dim*std::max(-hs.dHdx,0.0);
                }
                pH[fi+1]=pH[fi]+Hf; pS[fi+1]=pS[fi]+Sf; pK[fi+1]=pK[fi]+double(plan[fi].k);
            }
            const double hbar=pH[nf]/std::max(pK[nf],1.0);
            size_t moved=0; double xsum=0.0;
            for(size_t fi=0;fi<nf;++fi){
                const size_t a=fi>size_t(teq_span)?fi-size_t(teq_span):0, b=std::min(nf,fi+size_t(teq_span)+1);
                const double kk=std::max(pK[b]-pK[a],1.0), h=(pH[b]-pH[a])/kk, s=(pS[b]-pS[a])/kk;
                if(!(h>0.0) || !(s>0.0) || h>=teq_theta*hbar) continue;
                const double x=std::min(teq_max,teq_k*(teq_theta*hbar-h)/s);
                const int step=int(std::nearbyint(16.0*x)); if(step<=0) continue;
                for(int bb=0;bb<ERB_BANDS;++bb){ auto& ds=delta_scale[fi*ERB_BANDS+size_t(bb)]; if(int(ds)<448) ds=uint16_t(std::max(0,int(ds)-step)); }
                ++moved; xsum+=x;
            }
            (void)moved; (void)xsum;
#if defined(LXVOXEL_RESEARCH_ENV)
            if(std::getenv("LX_TEQ_STAT")) std::fprintf(stderr,"TEQ frames %zu of %zu, mean shift %.3f oct\n",moved,nf,moved?xsum/double(moved):0.0);
#endif
        }
    }
    // v0.54: adaptive side information (ext/sidecoder.hpp). Models and predictors run over the whole file.
    // LX_SIDE_AC: 0 = older syntax, 1 = adaptive, 2 (research, for testing) = adaptive with the side-bit estimates of
    // the older syntax, so that the encoder decides exactly as with 0 and the decoded audio can be compared.
    static const int side_ac_cfg=[](){const char* p=::lxvoxel_release_env("LX_SIDE_AC");return p?std::atoi(p):1;}();
    if(vox && side_ac_cfg!=0) vox->set_side_ac();
    static const bool side_steps_cfg=[](){const char* p=::lxvoxel_release_env("LX_SIDE_STEPS");return !p || std::atoi(p)!=0;}();
    if(vox && side_ac_cfg!=0 && side_steps_cfg) vox->set_side_steps();
    const bool side_ac=vox && vox->side_ac();
    const bool side_steps=side_ac && vox->side_steps();
    const bool side_est=side_ac && side_ac_cfg!=2;
    // Estimates of the side information for the rate model, measured on whole songs at 48..128 kbit/s: an intensity
    // angle of 6 bits costs about 3.6 bits in the adaptive coder, the control fields of a frame about 2 bits
    // instead of the 10 written (4 budgeted) before. The exact-rate loop of main.cpp corrects what is left.
    const auto is_frame_bits=[&](uint64_t raw_bits)->uint64_t{ return side_est?(3u*raw_bits+2u)/5u:raw_bits; };
    const uint64_t ctrl_frame_bits=side_est?2u:4u;
    // What the adaptive coder saves beyond those two, per frame, against the older syntax on which the rate model
    // (rho) was calibrated: 13 bits in the gains, flags and headers, 21 more with the step codes in the side stream.
    const double side_saved_frame_bits=side_est?(side_steps?34.0:13.0):0.0;
    std::vector<double> fbr_pred_sf_bits, fbr_pred_sf_slope, fbr_pred_prefix;
    std::vector<double> fbr_cell_slope, fbr_cell_w_rd, fbr_cell_w_mask;
    double fbr_coded_target_bits=0.0;
    double fbr_debug_pred_total=0.0, fbr_debug_slope_total=0.0, fbr_debug_fixed_bits=0.0;
    double fbr_pred_total_direct=0.0, fbr_slope_total_direct=0.0;
    if(fbr_physical_kbps>0.0){
        const size_t psf=(plan.size()+MODEL_SUPERFRAME-1)/MODEL_SUPERFRAME;
        if(fbr_nc_mode==0 || fbr_nc_mode==2){
            fbr_pred_sf_bits.assign(psf,0.0); fbr_pred_sf_slope.assign(psf,0.0); fbr_pred_prefix.assign(psf+1,0.0);
            fbr_cell_w_rd.assign(cells.size(),1.0);
            fbr_cell_w_mask.assign(cells.size(),1.0);
        }
        // both streaming FBR and the global noncausal Fast-FBR solver
        // need the local entropy Jacobian.  In Fast FBR it is the exact
        // constraint vector for the whole-song minimum-modulation projection.
        if(fbr_nc_mode==0 || fbr_nc_mode==2) fbr_cell_slope.assign(cells.size(),0.0);
        const double base_delta=std::sqrt(12.0/double(K_LONG))*std::exp2(-double(bpc));
        auto h_and_slope=[](double meanabs,double delta)->std::pair<double,double>{
            if(!(meanabs>0.0) || !(delta>0.0)) return {0.0,0.0};
            const double d=delta/meanabs, a=std::exp(-0.5*d);
            if(a<1e-15) return {0.0,0.0};
            if(a>1.0-1e-12) return {std::max(0.0,std::log2(2.0*std::numbers::e*meanabs/delta)),1.0};
            const auto hs=lx_rate::laplace_hs_interior(d,a);   // dHdx = dH / d log2(Delta), negative
            return {std::max(hs.H,0.0),std::max(-hs.dHdx,0.0)};
        };
        for(size_t fi=0;fi<plan.size();++fi){
            const size_t sf=fi/MODEL_SUPERFRAME; const auto& ed=edges_for(plan[fi].block); const bool smode=modes[fi]!=0;
            for(int b=0;b<ERB_BANDS;++b){
                const int n=ed[b+1]-ed[b], sk=int(delta_scale[fi*ERB_BANDS+b]); const int oct=sk>>4, frac=sk&15;
                const double delta=std::ldexp(base_delta*double(LX_DELTA_FRAC16[frac]),oct);
                const double dim=(b>=int(is_start[fi]))?double(n):2.0*double(n);
                const double l1=double(smode?statL1MS[fi][b]:statL1LR[fi][b]);
                const double meanabs=l1/std::max(2.0*double(n),1.0);
                const auto [H,S]=h_and_slope(meanabs,delta);
                const size_t ci=fi*ERB_BANDS+b;
                const double cellSlope=dim*S;
                const double cellBits=dim*H;
                fbr_pred_total_direct+=cellBits; fbr_slope_total_direct+=cellSlope;
                if(!fbr_cell_slope.empty()) fbr_cell_slope[ci]=cellSlope;
                if(fbr_nc_mode==0 || fbr_nc_mode==2){
                    // BW64 native: superframe physical budgets and measured index entropy.  The global
                    // noncausal file path never consumes these arrays, so skip
                    // their extra exp/mask work entirely there.
                    const double rr=double(allocation_bpc[ci]);
                    const double Drd=std::exp(double(cells[ci].loga)-rd_beta[ci]*rr);
                    fbr_cell_w_rd[ci]=std::max(dim*Drd,1e-30);
                    const double mask=std::max(double(statMask[fi][b]),1e-30);
                    fbr_cell_w_mask[ci]=std::max(dim*delta*delta/(12.0*mask),1e-30);
                    fbr_pred_sf_bits[sf]+=cellBits; fbr_pred_sf_slope[sf]+=cellSlope;
                }
            }
        }
        if(fbr_nc_mode==0 || fbr_nc_mode==2)
            for(size_t sf=0;sf<psf;++sf) fbr_pred_prefix[sf+1]=fbr_pred_prefix[sf]+fbr_pred_sf_bits[sf];
        // These two syntax terms are known before the quantizer pass and are
        // therefore reserved exactly.  SFC/rANS residual overhead is learned
        // causally from the already emitted superframes.
        uint64_t known_is_bits=0; for(size_t fi=0;fi<plan.size();++fi){const int ist=int(is_start[fi]);const bool on=ist<ERB_BANDS;const uint64_t ib=on?uint64_t((is_cfg==4?2:0)+(is_cfg==4?is_bits_cfg():is_code_count_cfg()*is_bits_cfg())):0u;known_is_bits+=(side_est?0u:1u)+is_frame_bits(ib);}
        const double fixed_tail_bits=double(ctrl_frame_bits*plan.size())+double(known_is_bits)-side_saved_frame_bits*double(plan.size());
        fbr_coded_target_bits=std::max(0.0,fbr_target_bits-fixed_tail_bits);
        fbr_debug_pred_total=(fbr_nc_mode==0)?fbr_pred_prefix.back():fbr_pred_total_direct;
        if(fbr_nc_mode==0){ for(double v:fbr_pred_sf_slope) fbr_debug_slope_total+=v; }
        else fbr_debug_slope_total=fbr_slope_total_direct;
        fbr_debug_fixed_bits=fixed_tail_bits;
        if(const char* dbg=::lxvoxel_release_env("LX_DEBUG_RATE_MODEL")){if(std::atoi(dbg)!=0) std::cout<<"rm_pred_bits="<<fbr_debug_pred_total<<" rm_slope="<<fbr_debug_slope_total<<" rm_fixed_bits="<<fbr_debug_fixed_bits<<" rm_kkt_mu="<<fbr_debug_kkt_mu<<" ";}
    }

    // production Fast FBR: noncausal whole-song physical-rate calibration.
    // The complete FEAR/KKT surface and final 1/16-octave delta_scale are known
    // before packet emission.  A stored physical-rate calibration converts the
    // analytical entropy surface into a whole-song target, then two bounded
    // Newton updates solve the global quantizer offset.  No coefficient is
    // quantized here and no pilot/second encode is required.
    if(fbr_nc_mode==2 && fbr_physical_kbps>0.0 && fbr_pred_total_direct>0.0){
        auto nc_hs=[](double meanabs,double delta)->std::pair<double,double>{
            if(!(meanabs>0.0) || !(delta>0.0)) return {0.0,0.0};
            const double d=delta/meanabs, a=std::exp(-0.5*d);
            if(a<1e-15) return {0.0,0.0};
            if(a>1.0-1e-12) return {std::max(0.0,std::log2(2.0*std::numbers::e*meanabs/delta)),1.0};
            const auto hs=lx_rate::laplace_hs_interior(d,a);
            return {std::max(hs.H,0.0),std::max(-hs.dHdx,0.0)};
        };
        const double nc_rho=[&](double target_kbps){
            if(const char* p=::lxvoxel_release_env("LX_FBR_NC_RHO")) return std::atof(p);
            // R220 measured low-rate physical anchor.  Same role as the frozen
            // R212 rho table: compensate the changed zero/SFC symbol mixture so
            // R339: one physical-rate model across the entire lossy range.
            // The former fixed <140-kbit/s RHO128_LOW caused severe 96-kbit/s
            // overshoot after the R338 sideinfo changes and prevented a smooth
            // 96/112/128 calibration.
            return double(lx::rate_model::rho(float(target_kbps)));
        }(fbr_physical_kbps);
        const double Htarget=fbr_coded_target_bits/std::max(nc_rho,1e-9);
        const double base_delta=std::sqrt(12.0/double(K_LONG))*std::exp2(-double(bpc));

        // Iteration 0 reuses the exact H/S values already accumulated by the
        // mandatory FBR predictor pass above.  This removes one full 48-band
        // whole-song entropy traversal with no change to the mathematical model.
        double Htot=fbr_pred_total_direct, Stot=fbr_slope_total_direct;
        for(int it=0;it<2;++it){
            if(it!=0){
                Htot=0.0; Stot=0.0;
                for(size_t fi=0;fi<plan.size();++fi){
                    const auto& ed=edges_for(plan[fi].block); const bool smode=modes[fi]!=0;
                    for(int b=0;b<ERB_BANDS;++b){
                        const int n=ed[b+1]-ed[b], sk=int(delta_scale[fi*ERB_BANDS+b]);
                        const double delta=std::ldexp(base_delta*double(LX_DELTA_FRAC16[sk&15]),sk>>4);
                        const double dim=(b>=int(is_start[fi]))?double(n):2.0*double(n);
                        const double l1=double(smode?statL1MS[fi][b]:statL1LR[fi][b]);
                        const double meanabs=l1/std::max(2.0*double(n),1.0);
                        const auto [H,S]=nc_hs(meanabs,delta);
                        const double cellSlope=dim*S;
                        Htot+=dim*H; Stot+=cellSlope;
                        fbr_cell_slope[fi*ERB_BANDS+b]=cellSlope;
                    }
                }
            }
            const double x=(Htot-Htarget)/std::max(Stot,1.0);
            if(std::abs(x)<(0.5/16.0)) break;

            // global noncausal minimum-modulation projection.
            // The uniform Newton step x and the minimum-L2 field below have
            // the same first-order entropy correction
            //
            //   C = sum_i S_i s_i = x * sum_i S_i .
            //
            // The minimum-norm solution is
            //
            //   s_i^MM = C S_i / sum_j S_j^2 .
            //
            // As in the validated R128 FBR70 controller, preserve 30% common
            // motion and project 70% onto the minimum-modulation direction.
            // Unlike R128 this is solved once over the complete song, so frame
            // zero has exactly the same future knowledge as every later frame.
            constexpr double NC_MM_BLEND=0.70;
            const double C=x*Stot;
            double den=0.0;
            for(double a:fbr_cell_slope) den+=a*a;
            const double lam=C/std::max(den,1e-30);
            bool changed=false;
            for(size_t ci=0;ci<delta_scale.size();++ci){
                const double smm=lam*fbr_cell_slope[ci];
                const double sh=(1.0-NC_MM_BLEND)*x + NC_MM_BLEND*smm;
                const int dsk=int(std::nearbyint(16.0*sh));
                if(dsk!=0){
                    delta_scale[ci]=uint16_t(std::clamp(int(delta_scale[ci])+dsk,0,30*16));
                    changed=true;
                }
            }
            if(!changed) break;
        }
    }

    // R220 constrained low-rate rebalance.  Preserve the calibrated full-band
    // Fast-FBR entropy point, then remove >18-kHz source entropy and spend exactly
    // that analytical budget below the cutoff while respecting tonal ridge caps.
    if(fbr_nc_mode==2 && ((hf_hybrid_profile && lowrate_cutoff) || (lowrate128 && lowrate_tone_floor))){
        auto lr_hs=[](double meanabs,double delta)->std::pair<double,double>{
            if(!(meanabs>0.0) || !(delta>0.0)) return {0.0,0.0};
            const double d=delta/meanabs,a=std::exp(-0.5*d);
            if(a<1e-15) return {0.0,0.0};
            if(a>1.0-1e-12) return {std::max(0.0,std::log2(2.0*std::numbers::e*meanabs/delta)),1.0};
            const auto hs=lx_rate::laplace_hs_interior(d,a);
            return {std::max(hs.H,0.0),std::max(-hs.dHdx,0.0)};
        };
        const double base=std::sqrt(12.0/double(K_LONG))*std::exp2(-double(bpc));
        const size_t ncells=plan.size()*ERB_BANDS;
        std::vector<double> lr_meanabs(ncells,0.0),lr_dim(ncells,0.0);

        // One coefficient pass per frame computes the active (<18-kHz) Laplace
        // statistics.  Newton iterations below touch only these cached scalars.
        for(size_t fi=0;fi<plan.size();++fi){
            const auto& fr=plan[fi]; const auto& ed=edges_for(fr.block);
            const int cb=lowrate_cut_bins(fr.k); const float* L=cL.data()+fr.coeff_off; const float* R=cR.data()+fr.coeff_off;
            const bool ms=modes[fi]!=0;
            for(int b=0;b<ERB_BANDS;++b){
                const size_t ci=fi*ERB_BANDS+size_t(b);
                const int lo=ed[b], hi=ed[b+1];
                const bool above=(lo>=cb);
                const bool keep_direct=(!above) || (hf_escape_mode>0 && lowrate_hf_direct[ci]);
                const int ahi=keep_direct?hi:std::min(hi,cb);
                const int n=std::max(0,ahi-lo);
                if(n<=0) continue;
                double l1=0.0;
                if(ms){
                    for(int i=lo;i<ahi;++i){const double m=(double(L[i])+R[i])*double(INV_SQRT2),ss=(double(L[i])-R[i])*double(INV_SQRT2);l1+=std::abs(m)+std::abs(ss);}
                }else{
                    for(int i=lo;i<ahi;++i) l1+=std::abs(double(L[i]))+std::abs(double(R[i]));
                }
                lr_meanabs[ci]=l1/std::max(2.0*double(n),1.0);
                lr_dim[ci]=(b>=int(is_start[fi]))?double(n):2.0*double(n);
            }
        }

        auto hs_cached=[&](size_t ci,int sk)->std::pair<double,double>{
            if(!(lr_dim[ci]>0.0)) return {0.0,0.0};
            const double delta=std::ldexp(base*double(LX_DELTA_FRAC16[sk&15]),sk>>4);
            const auto [H,S]=lr_hs(lr_meanabs[ci],delta);
            return {lr_dim[ci]*H,lr_dim[ci]*S};
        };

        // Reference entropy is the already calibrated full-band Fast-FBR point.
        // Reuse the frozen per-band L1 statistics; no coefficient rescan is needed.
        double Href=0.0;
        for(size_t fi=0;fi<plan.size();++fi){
            const auto& ed=edges_for(plan[fi].block); const bool ms=modes[fi]!=0;
            for(int b=0;b<ERB_BANDS;++b){
                const int n=ed[b+1]-ed[b],sk=int(delta_scale[fi*ERB_BANDS+b]);
                const double l1=double(ms?statL1MS[fi][b]:statL1LR[fi][b]);
                const double meanabs=l1/std::max(2.0*double(n),1.0);
                const double dim=(b>=int(is_start[fi]))?double(n):2.0*double(n);
                const double delta=std::ldexp(base*double(LX_DELTA_FRAC16[sk&15]),sk>>4);
                Href+=dim*lr_hs(meanabs,delta).first;
            }
        }

        // Enforce ridge floors before solving the residual budget.
        for(size_t ci=0;ci<delta_scale.size();++ci)
            delta_scale[ci]=uint16_t(std::min(int(delta_scale[ci]),int(tonal_scale_cap[ci])));

        for(int it=0;it<4;++it){
            double H=0.0,Sall=0.0;
            for(size_t ci=0;ci<ncells;++ci){
                const int sk=int(delta_scale[ci]); const auto [h,sl]=hs_cached(ci,sk); H+=h; Sall+=sl;
            }
            const double err=H-Href; if(std::abs(err)<1.0) break;

            // For a positive entropy error, tonal-floor cells are saturated and
            // cannot be coarsened; remove their slope from the active Newton set.
            double S=Sall;
            if(err>0.0){
                for(size_t ci=0;ci<ncells;++ci)
                    if(int(delta_scale[ci])>=int(tonal_scale_cap[ci])) S-=hs_cached(ci,int(delta_scale[ci])).second;
            }
            if(!(S>0.0)) break;
            const int dsk=int(std::nearbyint(16.0*err/S)); if(dsk==0) break;
            bool changed=false;
            for(size_t ci=0;ci<ncells;++ci){
                if(!(lr_dim[ci]>0.0)) continue;
                int next=std::clamp(int(delta_scale[ci])+dsk,0,30*16);
                next=std::min(next,int(tonal_scale_cap[ci]));
                if(next!=int(delta_scale[ci])){delta_scale[ci]=uint16_t(next);changed=true;}
            }
            if(!changed) break;
        }
    }

    // Dead R81 post-waterfill qabs optional path removed; it was compile-time disabled.

    // Obsolete disabled pilot-quantization rate solver removed in R108.1.


    // v0.52: fine common scale of the exact-rate loop (octaves, positive = finer). The step codes are fixed at this
    // point, so the file rate follows this value continuously; the codes alone move it in stairs of 1/16 octave.
    if(g_rate_fine_oct!=0.0) bpc=float(std::min(double(bpc)+g_rate_fine_oct,std::max(double(bpc),rate_bpc_cap)));
    if(vox) vox->set_base_delta(float(std::sqrt(12.0/double(K_LONG))*std::exp2(-double(bpc))));

    fear4w.stop();
    mdctR.stop();


    alignas(64) std::array<int32_t,K_LONG> qA{},qB{};

    // v0.2.7 entropy grammar:
    //   class: {zero,+,-}, conditioned by adjacent FEAR-ERB pair (24 contexts)
    //   magnitude low byte: conditioned by same 24 contexts
    //   magnitude high-present flag: one global binary model
    //   scale residual: median-2D prediction, low byte + 2-bit high symbol
    CtxQ44SoAModels<11,CLASS_TUPLE_CTX> class_model;
    CtxQ44SoAModels<MAG_ALPHA,MAG_CTX> mag_model;
    lx_rans4_fast::Model<256> scale_lo_model, lr_scale_model;
    {std::array<uint32_t,256> h{};h.fill(1);scale_lo_model.build_encoder_only(h);lr_scale_model.build_encoder_only(h);}
    std::array<uint64_t,256> scale_hist_mem{}, lr_scale_hist_mem{};

    lx_rans4_fast::Scratch rsClass,rsMag,rsScaleLo,rsLrScale;
    constexpr size_t MAX_COORD=size_t(2)*MODEL_SUPERFRAME*K_LONG;
    auto keyClass=std::make_unique_for_overwrite<uint16_t[]>(MAX_COORD);
    auto keyMag=std::make_unique_for_overwrite<uint16_t[]>(MAX_COORD);
    auto symScaleLo=std::make_unique_for_overwrite<uint8_t[]>(MODEL_SUPERFRAME*ERB_BANDS);
    auto symLrScale=std::make_unique_for_overwrite<uint8_t[]>(MODEL_SUPERFRAME*ERB_BANDS);
    auto symLrGroup=std::make_unique_for_overwrite<uint8_t[]>(MODEL_SUPERFRAME*ERB_BANDS);   // group index of each L/R symbol (context of the adaptive coder)
    std::vector<int16_t> lr_balance_q(plan.size()*ERB_BANDS,0);
    std::vector<std::array<float,ERB_BANDS>> lr_gain(plan.size());
    for(auto& g:lr_gain)g.fill(1.0f);
    std::array<std::array<int16_t,16>,4> lr_pred_prev{};
    std::array<std::array<uint8_t,16>,4> lr_pred_valid{};

    uint64_t bytes=0;double mse=0,en=0;size_t n1024=0,n512=0,n256=0,msc=0,is_frames=0,is_bands=0;uint64_t is_side_bits=0,sfc_bits=0;size_t sfc_frames=0;uint64_t prec_bins=0,prec_coords=0;uint64_t tns_side_bits=0,tns_frames=0;uint64_t sgc_side_bits=0,sgc_bands=0;
    // consecutive SFC exposure per top-8 band, in 2048-sample support units.
    // Product builds are deliberately frame-serial here because this state is a
    // decoder-synchronous temporal prior, not an encoder-only heuristic.
    std::array<double,lx_sfc::SFC_BANDS> sfc_diffuse_exposure{};
    // R204: lossless temporal magnitude-model predictor.  This state never
    // changes q; it only selects the rANS probability context.  State 0 means
    // no previous non-zero magnitude, states 1..3 are octave buckets of the
    // previous band's mean |q|: [1,2), [2,4), [4,inf).
    std::array<std::array<uint64_t,ERB_BANDS>,2> magpred_prev_q1{};
    std::array<std::array<uint32_t,ERB_BANDS>,2> magpred_prev_nz{};
    std::array<std::array<uint8_t,ERB_BANDS>,2> magpred_prev_valid{};
    // R206 research: decoder-synchronous long-term entropy memory across
    // 32-frame superframes. Integer EWMA, denominator 8; zero side information.
    std::array<std::array<uint64_t,11>,CLASS_TUPLE_CTX> class_hist_mem{};
    std::array<std::array<uint64_t,MAG_ALPHA>,MAG_CTX> mag_hist_mem{};
    double entropy_ns=0.0;uint64_t entropy_symbols=0;
    // Quantizer scale code is discrete (0..480) and bpc is constant for the
    // entire encode.  Materialize the exact float/double delta surfaces once;
    // frame hot loops then perform loads instead of repeated ldexp/multiply.
    const double quant_base_delta=std::sqrt(12.0/double(K_LONG))*std::exp2(-double(bpc));
    std::array<float,481> delta_code_f{};
    std::array<double,481> delta_code_d{};
    for(int sc=0;sc<=480;++sc){
        const int octave=sc>>4, fraction=sc&15;
        delta_code_f[sc]=std::ldexp(float(quant_base_delta)*lx_lattice::equal_volume_step(g_lattice_family)*LX_DELTA_FRAC16[fraction],octave);
        delta_code_d[sc]=std::ldexp(quant_base_delta*double(lx_lattice::equal_volume_step(g_lattice_family))*double(LX_DELTA_FRAC16[fraction]),octave);
    }
    const size_t nsf=(plan.size()+MODEL_SUPERFRAME-1)/MODEL_SUPERFRAME;

    // C44 duration-invariant causal physical-rate reservoir.
    // The old R81 controller divided the current cumulative bit debt by the
    // slope of *all remaining superframes* but applied the resulting correction
    // only to the current superframe. That made identical audio quantize
    // differently solely as a function of remaining file duration.
    //
    // C44 amortizes debt over a fixed H=8-superframe horizon and uses only
    // already-emitted packet bytes plus a causal multiplicative calibration rho
    // of the analytical entropy slope. No track-end quantity appears.
    //
    //   x     = debt / (H * rho * S_current)
    //   shift = A * tanh(x/A), H=8, A=1 octave
    //
    // The tanh map is linear at the origin and provides a continuous trust
    // region for large model errors; there are no signal-value branches.
    double res_pred_cum=0.0, res_actual_packet_bits_cum=0.0;
    // cumulative *assigned perceptual* payload budget.  This is distinct
    // from a uniform wall-clock schedule: bits intentionally granted to an
    // early hard superframe are not debt.
    double fbr_target_bits_cum=0.0;
    const double res_prior_bits=(!fbr_pred_sf_bits.empty())?std::max(fbr_pred_sf_bits.front(),1.0):1.0;
    constexpr double RES_H=8.0;
    constexpr double RES_A=1.0;
    // fast one-pass VBR controller.  Exact-rate mode intentionally keeps
    // the frozen R122 C44 controller above.  The fast path uses the same
    // analytical entropy forecast, but turns the already-observed model ratio
    // into a per-superframe physical-bit target and repays only half of the
    // accumulated debt in the next superframe.  This avoids the large,
    // duration-dependent overshoot of the old one-pass path without re-encoding.
    // Product default: Fast FBR.  The historical LX_R81_ONEPASS_RATE knob is
    // retained for compatibility: unset/nonzero = Fast FBR, zero = Exact FBR.
    const bool causal_vbr_fast=[](){
        const char* q=::lxvoxel_release_env("LX_R81_ONEPASS_RATE");
        return !q || std::atoi(q)!=0;
    }();
    // fast VBR: hybrid physical schedule. The perceptual FEAR/KKT
    // allocation is unchanged; only the one-pass physical-rate controller
    // blends the constant-time target with the normalized global entropy
    // complexity forecast, so hard superframes may spend more bits.
    constexpr double CAUSAL_VBR_BLEND=0.50;
    constexpr double CAUSAL_DEBT_H=2.0;
    constexpr double CAUSAL_TRUST_OCT=2.0;
    // research: project the required physical-rate correction over the
    // complete time-frequency cell set of the current superframe instead of
    // forcing a common quality jump on every cell.
    //   mode 0: R127 common shift
    //   mode 1: minimum ||s||^2
    //   mode 2: FEAR-RD curvature weighted
    //   mode 3: mask/noise-curvature weighted
    //   mode 4: FEAR-RD + temporal continuity (quadratic field)
    //   mode 5: mask curvature + temporal continuity (quadratic field)
    //   mode 6: geometric FEAR-RD x mask curvature
    //   mode 7: geometric curvature + temporal continuity
    //   mode 8/9/10: 25/50/75% minimum-modulation blended with common shift
    //   mode 11: production default, 70% minimum-modulation + 30% common shift
    // default: preserve 30% of the common-mode correction while projecting
    // 70% onto the minimum-modulation rate-slope direction. LX_FBR_PROJ remains
    // an explicit research override; unset means the production mode 11.
    const int fbr_proj_mode=[](){const char* p=::lxvoxel_release_env("LX_FBR_PROJ");return p?std::atoi(p):11;}();
    std::array<double,ERB_BANDS> fbr_prev_band_shift{};
    // research: startup physical-rate mini-model.  Mode 0 is the R129
    // reference (no SF0 correction). Modes 1..10 are deterministic analytical
    // priors evaluated before the first packet is emitted.  They use only the
    // frozen FEAR entropy forecast, known syntax budget and requested physical
    // rate; no signal-value branch is introduced in the quantizer loops.
    const int fbr_start_model=[](){const char* p=::lxvoxel_release_env("LX_FBR_START_MODEL");return p?std::atoi(p):0;}();
    // Conditional-D_n gains are needed only to synthesize optional encoder-side
    // recon PCM.  Normal .vox encoding lets the decoder derive them directly, so
    // do not allocate or rescan every quantized band in the product hot path.
    std::vector<std::array<float,ERB_BANDS>> recon_direct_gain_l,recon_direct_gain_r;
    if(recon){
        recon_direct_gain_l.resize(plan.size());recon_direct_gain_r.resize(plan.size());
        for(auto& g:recon_direct_gain_l)g.fill(1.0f);for(auto& g:recon_direct_gain_r)g.fill(1.0f);
    }
    const bool psq_enabled_hot = psq_enable_cfg()!=0;
    const int psq_detector_hot = psq_detector_cfg();
    const bool sgc_enabled_hot = sgc_enable_cfg()!=0;
    // Product configuration is immutable for one encode call.  Resolve all
    // environment-backed entropy-model knobs once, never in the superframe loop.
    const int class_mem_num=[](){const char* p=::lxvoxel_release_env("LX_CLASS_MEMORY_NUM"); if(p)return std::clamp(std::atoi(p),0,7); const char*q=::lxvoxel_release_env("LX_MODEL_MEMORY_NUM"); return q?std::clamp(std::atoi(q),0,7):5;}();
    const int mag_mem_num=[](){const char* p=::lxvoxel_release_env("LX_MAG_MEMORY_NUM"); if(p)return std::clamp(std::atoi(p),0,7); const char*q=::lxvoxel_release_env("LX_MODEL_MEMORY_NUM"); return q?std::clamp(std::atoi(q),0,7):5;}();
    const int class_backoff=[](){const char* p=::lxvoxel_release_env("LX_CLASS_BACKOFF"); if(p)return std::max(0,std::atoi(p)); const char*q=::lxvoxel_release_env("LX_PRED_BACKOFF"); return q?std::max(0,std::atoi(q)):8;}();
    const int mag_backoff=[](){const char* p=::lxvoxel_release_env("LX_MAG_BACKOFF"); if(p)return std::max(0,std::atoi(p)); const char*q=::lxvoxel_release_env("LX_PRED_BACKOFF"); return q?std::max(0,std::atoi(q)):16;}();
    const bool profile_entropy=[](){const char* p=::lxvoxel_release_env("LX_PROFILE_ENTROPY"); return p && std::atoi(p)!=0;}();
    lx_bwtile::Models bw_model; lx_bwtile::History bw_hist;   // decoder-synchronous, persistent
    lx_bwcc::Encoder bw_enc_store;                              // event buffer reused across superframes
    // TCQ forward traces: [0] scratch for LF, [1+ch] HF segment of channel ch, plus the
    // HF inputs of the first (pre-SFC) pass so the post-SFC pass resumes on the common prefix.
    struct TcqHfCache { alignas(32) std::array<float,K_LONG> y; std::array<uint8_t,K_LONG> g,t,p; int n=0; size_t frame=~size_t(0); };
    std::unique_ptr<lx_bwcc::TcqTrace[]> tcq_tr(new lx_bwcc::TcqTrace[4]);   // [0]/[3] LF ch0/ch1, [1]/[2] HF ch0/ch1
    std::unique_ptr<TcqHfCache[]> tcq_hf(new TcqHfCache[2]);
    lx_side::State side_state; lx_side::Stats side_stats;
    uint64_t old_is_bits=0, old_sgc_bits=0, old_ac_bits=0, old_sfc_bytes=0, old_side_syms=0, old_scale_bytes=0, old_lr_bytes=0;   // research statistics of the older syntax / of the rANS streams
#if defined(LXVOXEL_RESEARCH_ENV)
    static const bool side_stats_on=std::getenv("LX_SIDE_STATS")!=nullptr;   // research: cost per field class on stderr
#else
    constexpr bool side_stats_on=false;
#endif
    LXT_MARK(2);
    if(vox && max_superframes>=nsf) vox->stream_begin(uint32_t(plan.size()));   // v0.55: in-process EFX decode runs alongside
    for(size_t sf=0;sf<std::min(nsf,max_superframes);++sf){
        const size_t beg=sf*MODEL_SUPERFRAME,end=std::min(plan.size(),beg+MODEL_SUPERFRAME);
        double fbr_target_cur_assigned=0.0;
        double fbr_shift_applied=0.0;
        double bw64_shift=0.0;
        if(fbr_nc_mode==2 && fbr_physical_kbps>0.0 && !fbr_pred_sf_bits.empty()){

            // BW64 index RD feedback: exact bytes of previously serialized
            // algebraic symbols drive the remaining physical bit budget.
            // Unlike the D_n rho calibration this observes the actual
            // RM(1,6)/RM(3,6)/integer-residue stream rather than assuming
            // scalar-coefficient entropy. One forward encode pass only.
            const double duration_bits=fbr_physical_kbps*1000.0*double(ns)/double(SR);
            const double available=std::max(0.0,duration_bits-8.0*double(sizeof(vox_beta::Header)));
            const double predicted_total=std::max(fbr_pred_prefix.back(),1.0);
            const double predicted_current=fbr_pred_sf_bits[sf];
            const double elapsed_pred=fbr_pred_prefix[sf];
            const double remaining_pred=std::max(predicted_total-elapsed_pred,1.0);
            const double remaining_budget=std::max(0.0,available-res_actual_packet_bits_cum);
            const double target_current=remaining_budget*predicted_current/remaining_pred;
            const double slope=std::max(fbr_pred_sf_slope[sf],1.0);
            // rho is estimated only from real serialized packets; no static
            // coefficients fitted to the old quantizer or to song identities.
            const double actual_rho=(sf>0)?std::max(res_actual_packet_bits_cum,1.0)
                /std::max(res_pred_cum,1.0):1.0;
            const double forecast=actual_rho*predicted_current;
            const double correction=(forecast-target_current)/std::max(actual_rho*slope,1.0);
            // v0.52: this feedback is off in the product (profile LX_FBR_SF_FEEDBACK=0). It measured the real cost of
            // the coded superframes against the entropy forecast and moved the steps of the current superframe by the
            // cumulative ratio. The adaptive entropy models are still learning in the first seconds of a file, so that
            // ratio starts high and falls slowly: the first 10..30 s of every file were quantised up to 0.4 octave
            // coarser than the same music in the middle of the file, the end finer. Without the feedback every
            // superframe keeps the steps of the whole-track solution; the exact-rate loop of the caller moves the
            // common scale until the file rate fits.
            static const bool sf_feedback=[](){const char* p=::lxvoxel_release_env("LX_FBR_SF_FEEDBACK");return !p || std::atoi(p)!=0;}();
            bw64_shift=sf_feedback?CAUSAL_TRUST_OCT*std::tanh(correction/CAUSAL_TRUST_OCT):0.0;
#if defined(LXVOXEL_RESEARCH_ENV)
            { static FILE* sd=[](){const char* p=std::getenv("LX_DUMP_SF");return p?std::fopen(p,"w"):nullptr;}();
              if(sd){ if(sf==0) std::fprintf(sd,"# pass\n"); std::fprintf(sd,"%zu shift %.4f rho %.4f pred %.0f target %.0f\n",sf,bw64_shift,actual_rho,predicted_current,target_current); std::fflush(sd); } }
#endif
            fbr_shift_applied=bw64_shift;
            const int step=int(std::nearbyint(16.0*bw64_shift));
            for(size_t fi=beg;fi<end;++fi)for(int b=0;b<ERB_BANDS;++b){
                const size_t ci=fi*ERB_BANDS+b;
                delta_scale[ci]=uint16_t(std::clamp(int(delta_scale[ci])+step,0,30*16));
            }
            fbr_target_cur_assigned=target_current;
        }else if(fbr_nc_mode==0 && fbr_physical_kbps>0.0 && (sf>0 || fbr_start_model>0 || startup_pilot_entropy_bits>0.0 || (startup_pilots && sf<startup_pilots->entropy_bits.size())) && !fbr_pred_sf_bits.empty()){
            double rho=(res_actual_packet_bits_cum+res_prior_bits)/(res_pred_cum+res_prior_bits);
            const double S=std::max(fbr_pred_sf_slope[sf],1.0);
            if(sf==0){
                const size_t cur0=plan[beg].sample_pos;
                const size_t cur1=(end<plan.size())?plan[end].sample_pos:ns;
                const double target_uniform=fbr_physical_kbps*1000.0*double(cur1-cur0)/double(SR);
                const double pred_cur=std::max(fbr_pred_sf_bits[0],1.0);
                const double pred_total=std::max(fbr_pred_prefix.back(),1.0);
                const double total_phys=fbr_physical_kbps*1000.0*double(ns)/double(SR);
                const double header_bits=8.0*double(sizeof(vox_beta::Header));
                const double coded_phys=std::max(total_phys-header_bits,1.0);
                const double rho_track=coded_phys/pred_total;
                const double r_local=target_uniform/pred_cur;
                const double r_geom=std::sqrt(std::max(rho_track*r_local,1e-30));
                const double r_harm=2.0*rho_track*r_local/std::max(rho_track+r_local,1e-30);
                const double complexity=pred_cur/(pred_total/std::max(double(nsf),1.0));
                switch(fbr_start_model){
                    case 1: rho=1.0; break;
                    case 2: rho=rho_track; break;
                    case 3: rho=r_local; break;
                    case 4: rho=r_geom; break;
                    case 5: rho=r_harm; break;
                    case 6: rho=0.5*(rho_track+r_local); break;
                    case 7: rho=rho_track*std::sqrt(std::max(complexity,1e-30)); break;
                    case 8: rho=rho_track/std::sqrt(std::max(complexity,1e-30)); break;
                    case 9: rho=std::exp(0.75*std::log(std::max(rho_track,1e-30))+0.25*std::log(std::max(r_local,1e-30))); break;
                    case 10: rho=std::exp(0.25*std::log(std::max(rho_track,1e-30))+0.75*std::log(std::max(r_local,1e-30))); break;
                    default: break;
                }
            }
            double shift_log2=0.0;
            if(false){} // explicit initialization
            if((sf==0 && startup_pilot_entropy_bits>0.0) || (startup_pilots && sf<startup_pilots->entropy_bits.size())){
                const size_t cur0=plan[beg].sample_pos;
                const size_t cur1=(end<plan.size())?plan[end].sample_pos:ns;
                const double target_uniform=fbr_physical_kbps*1000.0*double(cur1-cur0)/double(SR);
                const double pred_cur=std::max(fbr_pred_sf_bits[sf],1.0);
                const double pred_total=std::max(fbr_pred_prefix.back(),1.0);
                const double total_phys=fbr_physical_kbps*1000.0*double(ns)/double(SR);
                const double header_bits=8.0*double(sizeof(vox_beta::Header));
                const double alloc_phys=std::max(total_phys-header_bits,1.0);
                const double rho_plan=alloc_phys/pred_total;
                const double plan_cur=alloc_phys*pred_cur/pred_total;
                const double target_cur=(1.0-CAUSAL_VBR_BLEND)*target_uniform + CAUSAL_VBR_BLEND*plan_cur;
                const double debt=res_actual_packet_bits_cum-fbr_target_bits_cum;
                const double desired_cur=std::max(0.0,target_cur-debt/CAUSAL_DEBT_H);
                double pe=startup_pilot_entropy_bits;
                if(startup_pilots && sf<startup_pilots->entropy_bits.size()) pe=startup_pilots->entropy_bits[sf];
                const double rho_pilot=std::max(pe/pred_cur,1e-12);
                fbr_target_cur_assigned=target_cur;
                const double x=(rho_plan*pred_cur-desired_cur)/std::max(rho_pilot*S,1.0);
                shift_log2=CAUSAL_TRUST_OCT*std::tanh(x/CAUSAL_TRUST_OCT);
            }else if(sf==0 && fbr_start_model>0){
                // Pre-startup mini-model: estimate the first superframe's physical
                // entropy cost from the whole-track analytical forecast, then give
                // SF0 its perceptual-complexity share before any packet history exists.
                const size_t cur0=plan[beg].sample_pos;
                const size_t cur1=(end<plan.size())?plan[end].sample_pos:ns;
                const double target_uniform=fbr_physical_kbps*1000.0*double(cur1-cur0)/double(SR);
                const double pred_cur=std::max(fbr_pred_sf_bits[0],1.0);
                const double pred_total=std::max(fbr_pred_prefix.back(),1.0);
                const double total_phys=fbr_physical_kbps*1000.0*double(ns)/double(SR);
                const double header_bits=8.0*double(sizeof(vox_beta::Header));
                const double alloc_phys=std::max(total_phys-header_bits,1.0);
                const double rho_track=alloc_phys/pred_total;
                const double plan_linear=alloc_phys*pred_cur/pred_total;
                auto power_plan=[&](double p)->double{
                    double den=0.0; for(double v:fbr_pred_sf_bits) den+=std::pow(std::max(v,1.0),p);
                    return alloc_phys*std::pow(pred_cur,p)/std::max(den,1e-30);
                };
                double target_cur=target_uniform;
                double rho0=rho_track;
                switch(fbr_start_model){
                    case 1: target_cur=target_uniform; break;
                    case 2: target_cur=plan_linear; break;
                    case 3: target_cur=0.75*target_uniform+0.25*plan_linear; break;
                    case 4: target_cur=0.50*target_uniform+0.50*plan_linear; break;
                    case 5: target_cur=0.25*target_uniform+0.75*plan_linear; break;
                    case 6: target_cur=power_plan(0.50); break;
                    case 7: target_cur=power_plan(0.75); break;
                    case 8: target_cur=0.50*target_uniform+0.50*power_plan(0.50); break;
                    case 9: target_cur=0.50*target_uniform+0.50*power_plan(0.75); break;
                    case 10: target_cur=0.25*target_uniform+0.75*power_plan(0.75); break;
                    default: break;
                }
                fbr_target_cur_assigned=target_cur;
                const double x=(rho0*pred_cur-target_cur)/std::max(rho0*S,1.0);
                shift_log2=CAUSAL_TRUST_OCT*std::tanh(x/CAUSAL_TRUST_OCT);
            }else if(causal_vbr_fast){
                const size_t cur0=plan[beg].sample_pos;
                const size_t cur1=(end<plan.size())?plan[end].sample_pos:ns;
                const double target_uniform=fbr_physical_kbps*1000.0*double(cur1-cur0)/double(SR);
                const double pred_cur=(sf<fbr_pred_sf_bits.size())?fbr_pred_sf_bits[sf]:target_uniform;

                // Complexity-aware physical schedule.  The already-computed
                // global FEAR/KKT entropy forecast is used only as a normalized
                // VBR *shape*: hard superframes are explicitly allowed more
                // physical bits, easy ones fewer.  This does not re-waterfill
                // or re-encode coefficients.
                const double pred_total=std::max(fbr_pred_prefix.empty()?0.0:fbr_pred_prefix.back(),1.0);
                const double total_phys=fbr_physical_kbps*1000.0*double(ns)/double(SR);
                const double header_bits=8.0*double(sizeof(vox_beta::Header));
                const double alloc_phys=std::max(total_phys-header_bits,0.0);
                const double plan_cur=alloc_phys*pred_cur/pred_total;

                const double target_cur=(1.0-CAUSAL_VBR_BLEND)*target_uniform
                                      + CAUSAL_VBR_BLEND*plan_cur;
                // Only deviation from budgets that were actually assigned in
                // earlier superframes is feedback error.  In particular, an
                // intentional SF0 startup allocation is never reclassified as
                // debt against a different retrospective schedule.
                const double debt=res_actual_packet_bits_cum-fbr_target_bits_cum;
                const double desired_cur=std::max(0.0,target_cur-debt/CAUSAL_DEBT_H);
                fbr_target_cur_assigned=target_cur;
                const double x=(rho*pred_cur-desired_cur)/std::max(rho*S,1.0);
                shift_log2=CAUSAL_TRUST_OCT*std::tanh(x/CAUSAL_TRUST_OCT);
            }else{
                const double debt=res_actual_packet_bits_cum-fbr_target_bits_cum;
                fbr_target_cur_assigned=fbr_physical_kbps*1000.0*
                    double(((end<plan.size())?plan[end].sample_pos:ns)-plan[beg].sample_pos)/double(SR);
                // Frozen R122/C44 controller used by the exact outer-rate path.
                const double x=debt/std::max(RES_H*rho*S,1.0);
                shift_log2=RES_A*std::tanh(x/RES_A);
            }
            fbr_shift_applied=shift_log2;
            if(fbr_proj_mode==0){
                const int shift_sk=int(std::nearbyint(16.0*shift_log2));
                for(size_t fi=beg;fi<end;++fi) for(int b=0;b<ERB_BANDS;++b){
                    const size_t ci=fi*ERB_BANDS+b;
                    delta_scale[ci]=uint16_t(std::clamp(int(delta_scale[ci])+shift_sk,0,30*16));
                }
                for(int b=0;b<ERB_BANDS;++b) fbr_prev_band_shift[b]=shift_log2;
            }else{
                // Required first-order entropy reduction in bits.
                const double C=shift_log2*S;
                const size_t nfcur=end-beg;
                std::vector<double> avec(nfcur*ERB_BANDS), wvec(nfcur*ERB_BANDS), zvec(nfcur*ERB_BANDS);
                for(size_t lf=0;lf<nfcur;++lf){
                    const size_t fi=beg+lf;
                    for(int b=0;b<ERB_BANDS;++b){
                        const size_t ci=fi*ERB_BANDS+b, k=lf*ERB_BANDS+b;
                        avec[k]=fbr_cell_slope[ci];
                        if(fbr_proj_mode==2 || fbr_proj_mode==4) wvec[k]=fbr_cell_w_rd[ci];
                        else if(fbr_proj_mode==3 || fbr_proj_mode==5) wvec[k]=fbr_cell_w_mask[ci];
                        else if(fbr_proj_mode==6 || fbr_proj_mode==7) wvec[k]=std::sqrt(fbr_cell_w_rd[ci]*fbr_cell_w_mask[ci]);
                        else wvec[k]=1.0;
                    }
                }
                if(fbr_proj_mode<=3 || fbr_proj_mode==6 || (fbr_proj_mode>=8 && fbr_proj_mode<=11)){
                    // min sum_i w_i s_i^2  s.t. sum_i a_i s_i = C
                    double den=0.0;
                    for(size_t k=0;k<avec.size();++k) den += avec[k]*avec[k]/std::max(wvec[k],1e-30);
                    const double lam=C/std::max(den,1e-30);
                    for(size_t k=0;k<avec.size();++k) zvec[k]=lam*avec[k]/std::max(wvec[k],1e-30);
                    if(fbr_proj_mode>=8 && fbr_proj_mode<=11){
                        const double th=(fbr_proj_mode==11) ? 0.70 : 0.25*double(fbr_proj_mode-7);
                        for(size_t k=0;k<zvec.size();++k) zvec[k]=(1.0-th)*shift_log2 + th*zvec[k];
                    }
                }else{
                    // Whole-superframe quadratic time-frequency field. For each
                    // ERB solve the exact tridiagonal system generated by
                    //   sum w s^2 + sum sqrt(w_t w_{t-1})(s_t-s_{t-1})^2
                    // with the previous superframe band state as the boundary.
                    // One global Lagrange multiplier then enforces the bit target.
                    std::vector<double> y(avec.size(),0.0);
                    double aden=0.0, abase=0.0;
                    for(int b=0;b<ERB_BANDS;++b){
                        const size_t n=nfcur;
                        std::vector<double> lo(n),di(n),hi(n),rhsA(n),rhsP(n);
                        for(size_t t=0;t<n;++t){
                            const size_t k=t*ERB_BANDS+b;
                            const double w=std::max(wvec[k],1e-30);
                            di[t]=w; rhsA[t]=avec[k]; rhsP[t]=0.0;
                            if(t>0){const double v=std::sqrt(w*std::max(wvec[(t-1)*ERB_BANDS+b],1e-30)); lo[t]=-v; di[t]+=v;}
                            if(t+1<n){const double v=std::sqrt(w*std::max(wvec[(t+1)*ERB_BANDS+b],1e-30)); hi[t]=-v; di[t]+=v;}
                        }
                        // Previous-SF boundary is another temporal edge.
                        if(n){ const double v=std::max(wvec[b],1e-30); di[0]+=v; rhsP[0]=v*fbr_prev_band_shift[b]; }
                        auto solveTri=[&](std::vector<double> rhs){
                            std::vector<double> c=hi,d=di;
                            for(size_t i=1;i<n;++i){const double m=lo[i]/std::max(d[i-1],1e-30);d[i]-=m*c[i-1];rhs[i]-=m*rhs[i-1];}
                            if(n){rhs[n-1]/=std::max(d[n-1],1e-30);for(size_t ii=n-1;ii-->0;)rhs[ii]=(rhs[ii]-c[ii]*rhs[ii+1])/std::max(d[ii],1e-30);}
                            return rhs;
                        };
                        const auto ya=solveTri(rhsA);
                        const auto yp=solveTri(rhsP);
                        for(size_t t=0;t<n;++t){const size_t k=t*ERB_BANDS+b;y[k]=ya[t];zvec[k]=yp[t];abase+=avec[k]*yp[t];aden+=avec[k]*ya[t];}
                    }
                    const double lam=(C-abase)/std::max(aden,1e-30);
                    for(size_t k=0;k<zvec.size();++k) zvec[k]+=lam*y[k];
                }
                // Same continuous trust region as R127, now cell-local.
                std::array<double,ERB_BANDS> bsum{}; std::array<double,ERB_BANDS> bdim{};
                for(size_t lf=0;lf<nfcur;++lf){
                    const size_t fi=beg+lf;
                    for(int b=0;b<ERB_BANDS;++b){
                        const size_t k=lf*ERB_BANDS+b,ci=fi*ERB_BANDS+b;
                        const double sh=CAUSAL_TRUST_OCT*std::tanh(zvec[k]/CAUSAL_TRUST_OCT);
                        const int sk=int(std::nearbyint(16.0*sh));
                        delta_scale[ci]=uint16_t(std::clamp(int(delta_scale[ci])+sk,0,30*16));
                        const double d=double(cells[ci].dim);bsum[b]+=d*sh;bdim[b]+=d;
                    }
                }
                for(int b=0;b<ERB_BANDS;++b) fbr_prev_band_shift[b]=bsum[b]/std::max(bdim[b],1.0);
            }
        }
        // Normative step grid: round the FEAR/FBR step code to the nearest
        // SCALE_GRID multiple (log-domain rounding) before it is transmitted.
        for(size_t fi=beg;fi<end;++fi)for(int b=0;b<ERB_BANDS;++b){
            constexpr int G=vox_beta::SCALE_GRID; const size_t ci=fi*ERB_BANDS+size_t(b);
            delta_scale[ci]=uint16_t(std::clamp(((int(delta_scale[ci])+G/2)/G)*G,0,(480/G)*G));
        }
        vox_beta::SuperframePacket vp;
        if(vox){ vp.h.frame_count=uint16_t(end-beg); vp.side.reserve(end-beg); vp.block_hi.assign((((end-beg)+7u)>>3)*(vox->var_overlap()?2u:1u),0u); }
        // Fixed superframe geometry: keep decision scratch on the stack and avoid
        // six heap allocations per superframe. Only indices [0,end-beg) are used.
        std::array<SfcFrameDecision,MODEL_SUPERFRAME> sf_sfc{};
        std::array<std::array<uint8_t,lx_sfc::SFC_BANDS>,MODEL_SUPERFRAME> sf_ac_on{}, sf_ac_gain{};
        std::array<std::array<uint8_t,ERB_BANDS>,MODEL_SUPERFRAME> sf_sgc_on{}, sf_sgc_q{};
        std::array<std::array<uint32_t,11>,CLASS_TUPLE_CTX> hClass{};
        std::array<std::array<uint32_t,MAG_ALPHA>,MAG_CTX> hMag{};
        std::array<uint32_t,256> hScaleLo{},hLrScale{};
        size_t nClass=0,nMag=0,nScale=0,nLrScale=0,raw_hi_bytes=0,raw_scale_bytes=0,raw_lr_scale_bytes=0;
        std::vector<uint8_t> bw64_index_payload;
        lx_bwcc::Encoder& bw_enc=bw_enc_store; bw_enc.clear();   // buffer capacity persists across superframes
        uint32_t bw64_index_count=0;

        // Decoder-known scale surface first: exact integer predictor, no reference.
        for(size_t fi=beg;fi<end;++fi){
            for(int b=0;b<ERB_BANDS;++b){
                const int pred=scale_predict(delta_scale,fi,b);
                const int32_t d=(int32_t(delta_scale[fi*ERB_BANDS+b])-pred)/vox_beta::SCALE_GRID;
                const uint32_t zz=zigzag_i32(d);
                const uint8_t ssym=uint8_t(std::min(zz,255u));
                symScaleLo[nScale]=ssym;++hScaleLo[ssym];++nScale;
                const uint32_t esc=uint32_t(zz>=255u);
                raw_scale_bytes+=esc*(1u+uint32_t(zz>=128u)+uint32_t(zz>=16384u)+uint32_t(zz>=2097152u)+uint32_t(zz>=268435456u));
                if(vox && esc) vox_beta::put_uleb128(vp.scale_raw,zz);
            }
        }

        // R332 normative true-independent L/R geometry is signalled per EGV,
        // i.e. at the exact vector granularity where D_n parity is enforced.
        // q is a signed 1/16-octave axis offset:
        //   Delta_L = Delta_g * 2^(q/16), Delta_R = Delta_g * 2^(-q/16).
        // One q per EGV avoids paying 48 independent side symbols per frame while
        // keeping L/R truly independent inside every lattice vector.
        for(size_t fi=beg;fi<end;++fi){
            for(int b=0;b<ERB_BANDS;++b){lr_balance_q[fi*ERB_BANDS+size_t(b)]=0;lr_gain[fi][b]=1.0f;}
            if(modes[fi]!=0) continue;
            const int istart=int(is_start[fi]);
            const int bt=int(plan[fi].block);
            auto code_groups=[&](const auto& groups){
                int gi=0; int left_q=0;
                for(const auto g:groups){
                    const int b0=int(g.b0), b1=std::min<int>(int(g.b1),istart);
                    if(b0>=b1){++gi;continue;}
                    double el=0.0,er=0.0;
                    int qlo=-480,qhi=480;
                    for(int b=b0;b<b1;++b){
                        el+=double(statEL[fi][b]);er+=double(statER[fi][b]);
                        const int common=int(delta_scale[fi*ERB_BANDS+size_t(b)]);
                        qlo=std::max(qlo,std::max(-common,common-480));
                        qhi=std::min(qhi,std::min(480-common,common));
                    }
                    el=std::max(el,std::numeric_limits<double>::min());
                    er=std::max(er,std::numeric_limits<double>::min());
                    const int q=std::clamp(int(std::nearbyint(4.0*std::log2(el/er))),qlo,qhi);
                    const float group_gain=std::exp2(float(q)*(1.0f/16.0f));
                    for(int b=b0;b<b1;++b){
                        lr_balance_q[fi*ERB_BANDS+size_t(b)]=int16_t(q);
                        lr_gain[fi][b]=group_gain;
                    }
                    int pred=left_q;
                    if(lr_pred_valid[bt][gi]){
                        const int top=int(lr_pred_prev[bt][gi]);
                        pred=(gi==0)?top:int(std::nearbyint(0.5*double(left_q+top)));
                    }
                    const uint32_t zz=zigzag_i32(int32_t(q-pred));
                    const uint8_t ssym=uint8_t(std::min(zz,255u));
                    symLrScale[nLrScale]=ssym;symLrGroup[nLrScale]=uint8_t(gi);++hLrScale[ssym];++nLrScale;
                    const uint32_t esc=uint32_t(zz>=255u);
                    raw_lr_scale_bytes+=esc*(1u+uint32_t(zz>=128u)+uint32_t(zz>=16384u)+uint32_t(zz>=2097152u)+uint32_t(zz>=268435456u));
                    if(vox && esc) vox_beta::put_uleb128(vp.lr_raw,zz);
                    lr_pred_prev[bt][gi]=int16_t(q);lr_pred_valid[bt][gi]=1u;
                    left_q=q;++gi;
                }
            };
            switch(plan[fi].block){
                case BlockSize::Long2048:code_groups(EGV_LONG);break;
                case BlockSize::Medium1024:code_groups(EGV_1024);break;
                case BlockSize::Short512:code_groups(EGV_SHORT);break;
                case BlockSize::Micro256:code_groups(EGV_256);break;
            }
        }

        // Diffuse Guard carries decoder-synchronous state across frames, so
        // this decision/reconstruction pass is intentionally frame-serial.
        alignas(64) std::array<float,ERB_BANDS> energy_prev_src_amp{},energy_prev_q_amp{};
        std::array<uint8_t,ERB_BANDS> energy_prev_valid{};
        alignas(64) std::array<float,ERB_BANDS> shell_prev_src_amp{},shell_prev_q_amp{};
        std::array<uint8_t,ERB_BANDS> shell_prev_valid{};
        for(long long fi_ll=(long long)beg;fi_ll<(long long)end;++fi_ll){
            const size_t fi=(size_t)fi_ll;
                    const auto&fr=plan[fi];float*l=cL.data()+fr.coeff_off,*r=cR.data()+fr.coeff_off;const bool smode=modes[fi]!=0;
                    if(lxvoxel_profile::mono() && !smode) throw std::runtime_error("mono core: L/R frame");
            // TNS is not part of the current bitstream.  Quantization reads the
            // transform coefficients in-place; do not materialize the obsolete
            // legacy TNS scratch spectra here.
            const float*qLsrc=l; const float*qRsrc=r;
            const bool indep_lr_hot=indep_lr_cfg()!=0;
            const auto sfc_guard_exposure=sfc_diffuse_exposure;
            const double base_delta=quant_base_delta;
            alignas(64) std::array<float,ERB_BANDS> band_delta{};
            alignas(64) std::array<double,ERB_BANDS> band_delta_d{};
            for(int b=0;b<ERB_BANDS;++b){
                const int scale_code=int(delta_scale[fi*ERB_BANDS+b]);
                band_delta[b]=delta_code_f[size_t(scale_code)];
                band_delta_d[b]=delta_code_d[size_t(scale_code)];
            }

            double frame_error_energy=0.0,frame_source_energy=0.0;
            // v0.41 normative direct-coordinate lattice tiling (quant/bw_tile.hpp).
            // Only decoder-known direct coordinates enter the Barnes-Wall family
            // L_6..L_0; SFC/CPM/AC bands never carry lattice coordinates, so
            // every transmitted vector is a lattice point by construction and
            // no post-hoc re-projection exists.
            const auto& bw_edges=edges_for(fr.block);
            lx_bwtile::Geom bw_geom{bw_edges.data(),fr.k,int(is_start[fi]),uint8_t(0),uint8_t(0),lx_bwtile::cut_bins(fr.k),g_lattice_family,nullptr};
            bw_geom.mono=lxvoxel_profile::mono();   // v0.57: mono core, S is never coded
            for(int b=lx_bwtile::HF0;b<ERB_BANDS;++b){
                const size_t ci=fi*ERB_BANDS+size_t(b);
                const bool esc=!(hf_hybrid_profile && lowrate_cutoff) || (hf_escape_mode>0 && lowrate_hf_direct[ci]);
                if(lx_bwtile::is_cut(bw_geom,b) && esc) bw_geom.esc_mask|=uint8_t(1u<<(b-lx_bwtile::HF0));
            }
            alignas(64) std::array<uint8_t,2*K_LONG> bw_tfam{};
            bw_geom.tfam=bw_tfam.data();
            alignas(64) std::array<float,K_LONG> bw_inv_a{},bw_inv_b{};
            {
                const int istart=int(is_start[fi]);
                for(int b=0;b<ERB_BANDS;++b){
                    const int lo=bw_edges[b],hi=bw_edges[b+1];
                    const float d=band_delta[b];
                    const float g=(!smode && indep_lr_hot && b<istart)?lr_gain[fi][b]:1.f;
                    const float da=d*g,db=d/g;
                    for(int i=lo;i<hi;++i){ const float ww=lx_warp_weight(b,i-lo,hi-lo); bw_inv_a[i]=ww/da; bw_inv_b[i]=ww/db; }
                }
            }
            // Normalised source coordinate of bin i (band b) in the quantizer basis.
            const auto bw_input=[&](int ch,int b,int i)->float{
                const float L=qLsrc[i],R=qRsrc[i];
                if(b>=int(is_start[fi])) return ch?0.f:intensity_shape_sample(L,R,is_angle[fi][b],is_src_l[fi][b],is_src_r[fi][b],band_delta[b])*bw_inv_a[i];
                if(smode) return (ch?(L-R):(L+R))*INV_SQRT2*bw_inv_a[i];
                return ch?R*bw_inv_b[i]:L*bw_inv_a[i];
            };
            // FEAR-TCQ research: encoder-only distortion weighting.
            static const int fear_tcq_mode=[](){const char* p=::lxvoxel_release_env("LX_FEAR_TCQ");return p?std::atoi(p):0;}();
            std::array<float,ERB_BANDS> ftw{},ftm{};
            ftw.fill(1.f);
            if(fear_tcq_mode==1 || fear_tcq_mode==2 || fear_tcq_mode==3 || fear_tcq_mode==4 || fear_tcq_mode==7){
                double norm=0.,tnorm=0.,dims=0.;
                std::array<double,ERB_BANDS> lw{};
                for(int b=0;b<ERB_BANDS;++b){
                    const double d=bw_edges[b+1]-bw_edges[b];
                    lw[b]=cells[fi*ERB_BANDS+b].loga;
                    if(fear_tcq_mode==2 || fear_tcq_mode==4 || fear_tcq_mode==7) lw[b]+=2.*std::log(double(band_delta[b]));
                    norm+=d*lw[b]; tnorm+=d*std::max(0.f,statFearTonal[fi][b]); dims+=d;
                }
                norm/=std::max(1.,dims); tnorm/=std::max(1.,dims);
                for(int b=0;b<ERB_BANDS;++b){
                    if(fear_tcq_mode==1 || fear_tcq_mode==2 || fear_tcq_mode==4 || fear_tcq_mode==7) ftw[b]=float(std::exp(lw[b]-norm));
                    if(fear_tcq_mode==3 || fear_tcq_mode==4){const double t=std::max(0.f,statFearTonal[fi][b]); ftm[b]=float(t/(t+tnorm+1e-30));}
                }
            }
            // Rate table of the current entropy model (constant within the frame).
            alignas(16) std::array<float,lx_bwcc::TCQ_TAB> tcq_tab;
            if(g_lattice_family==lx_lattice::TCQ) lx_bwcc::tcq_rate_table(bw_model.bw,tcq_tab.data());
            // Quantize segment [b0,b1) of both channels on the current geometry.
            const auto bw_quantize_segment=[&](int b0,int b1){
                alignas(64) int16_t bins[K_LONG]; alignas(64) uint8_t bandof[K_LONG];
                alignas(32) float y[64]; alignas(32) int32_t v[64];
                if(g_lattice_family==lx_lattice::TCQ){
                    // Gather both channels, then run the 4-state trellis per channel (the post-SFC
                    // pass resumes on the common input prefix).  An 8-lane two-channel trellis was
                    // measured: no gain (the per-coefficient table gathers dominate, not lane count).
                    static const float lmul=[](){const char*p=::lxvoxel_release_env("LXR_TCQL");return p?float(std::atof(p)):1.f;}();
                    // v0.46: separate rate price for L/R frames (LXR_TCQL_LR, default = LXR_TCQL). Uncorrelated or hard-panned
                    // material, which is what L/R frames carry, was measured clearly worse with a rate price at low rates.
                    static const float lmul_lr=[](){const char*p=::lxvoxel_release_env("LXR_TCQL_LR");return p?float(std::atof(p)):-1.f;}();
                    const float lam=(fear_tcq_mode==5?1.f:((smode || lmul_lr<0.f)?lmul:lmul_lr))*lx_bwcc::TCQ_LAMBDA;
                    struct Ch { alignas(64) int16_t bins[K_LONG]; alignas(64) uint8_t band[K_LONG],g[K_LONG],t[K_LONG],p[K_LONG]; alignas(32) float y[K_LONG],w[K_LONG],m[K_LONG],price[K_LONG],pen[K_LONG]; alignas(32) int32_t v[K_LONG]; int n=0,start=0; bool dead=false; };
                    static thread_local Ch cs[2];
                    const bool hf=b0>=lx_bwtile::HF0;
                    for(int ch=0;ch<2;++ch){
                        Ch& c=cs[ch];
                        int32_t* q=ch?qB.data():qA.data();
                        for(int i=bw_edges[b0];i<bw_edges[b1];++i) q[i]=0;
                        const int n=lx_bwtile::gather(bw_geom,ch,b0,b1,c.bins,c.band); c.n=n; c.start=0;
                        lx_bwtile::tile_ctx(bw_hist,ch,fr.k,c.bins,c.band,n,c.g,c.t,qA);
                        for(int p=0;p<n;){ const int N=1<<lx_bwtile::next_m(n-p); for(int t=0;t<N;++t) c.p[p+t]=uint8_t(t<255?t:255); p+=N; }
                        for(int t=0;t<n;++t) c.y[t]=bw_input(ch,c.band[t],c.bins[t]);
                        // v0.48 fix, narrowed in v0.49: a band at (or within two octaves of) the coarsest step code in which no
                        // coefficient reaches half a step carries nothing. A non-zero index there is decoded with an absurd
                        // amplitude, and the trellis with a rate price sometimes took one to change its state (digital silence at
                        // 41..88 kbps since v0.45: output up to 400 times full scale). Such bands are forced to zero: input 0
                        // and a prohibitive penalty on every non-zero candidate. A band at that code that does hold coefficients
                        // above half a step (a loud noise attack right after silence, mainly at high rates) is coded normally;
                        // v0.48 silenced those too.
                        c.dead=false;
                        { std::array<float,ERB_BANDS> ymax{};
                          for(int t=0;t<n;++t) ymax[c.band[t]]=std::max(ymax[c.band[t]],std::fabs(c.y[t]));
                          for(int t=0;t<n;++t){ const bool d=int(delta_scale[fi*ERB_BANDS+size_t(c.band[t])])>=448 && ymax[c.band[t]]<0.5f; c.pen[t]=d?-1.0e9f:0.f; if(d){ c.y[t]=0.f; c.dead=true; } } }
                        if(fear_tcq_mode && fear_tcq_mode!=6){for(int t=0;t<n;++t){ c.w[t]=ftw[c.band[t]]; c.m[t]=ftm[c.band[t]]; c.price[t]=1.f; }}
                        if(fear_tcq_mode>=5){
                            std::array<double,ERB_BANDS> sum{}; std::array<int,ERB_BANDS> count{};
                            std::array<float,ERB_BANDS> slope{};
                            for(int t=0;t<n;++t){sum[c.band[t]]+=std::abs(c.y[t]); ++count[c.band[t]];}
                            double mean=0.;
                            for(int b=b0;b<b1;++b){slope[b]=lx_bwcc::tcq_laplace_slope(float(sum[b]/std::max(1,count[b])))/lx_bwcc::TCQ_LAMBDA; mean+=count[b]*slope[b];}
                            // 5 = absolute scalar RD slope; 6/7 = preserve the existing average local price.
                            const float norm=fear_tcq_mode==5?1.f:float(n/std::max(mean,1e-30));
                            for(int t=0;t<n;++t) c.price[t]=slope[c.band[t]]*norm;
                            // research (LXP qtot diagnosis): band-group rate-price multipliers.
                            // Higher price in a group = more zeros / coarser trellis choices there.
                            // LX_TCQ_PMID applies to band centres in [LX_TCQ_MID_LO, LX_TCQ_MID_HI),
                            // LX_TCQ_PHI to [LX_TCQ_MID_HI, LX_TCQ_HI_HI). Encoder-only.
                            static const float pmid=[](){const char*p=::lxvoxel_release_env("LX_TCQ_PMID");return p?float(std::atof(p)):1.f;}();
                            static const float phi=[](){const char*p=::lxvoxel_release_env("LX_TCQ_PHI");return p?float(std::atof(p)):1.f;}();
                            if(pmid!=1.f || phi!=1.f){
                                static const float flo=[](){const char*p=::lxvoxel_release_env("LX_TCQ_MID_LO");return p?float(std::atof(p)):300.f;}();
                                static const float fmh=[](){const char*p=::lxvoxel_release_env("LX_TCQ_MID_HI");return p?float(std::atof(p)):4000.f;}();
                                static const float fhh=[](){const char*p=::lxvoxel_release_env("LX_TCQ_HI_HI");return p?float(std::atof(p)):11000.f;}();
                                std::array<float,ERB_BANDS> gm{}; double lo=0.;
                                for(int b=0;b<ERB_BANDS;++b){ const double w=double(LX_ERB_WIDTH_2048[b]); const double fcb=(lo+0.5*w)*(24000.0/2048.0); lo+=w;
                                    gm[b]=(fcb>=flo && fcb<fmh)?pmid:((fcb>=fmh && fcb<fhh)?phi:1.f); }
                                for(int t=0;t<n;++t) c.price[t]*=gm[c.band[t]];
                            }
                            // research (LXP stereo diagnosis): rate price of the side channel in M/S frames.
                            // <1 keeps small side coefficients alive instead of zeroing them (L/R level
                            // balance of panned sources); IS bands are untouched (ch B is zero there).
                            static const float pside=[](){const char*p=::lxvoxel_release_env("LX_TCQ_PSIDE");return p?float(std::atof(p)):1.f;}();
                            if(pside!=1.f && ch==1 && smode){ for(int t=0;t<n;++t) c.price[t]*=pside; }
                        }
                        if(hf){
                            TcqHfCache& hc=tcq_hf[size_t(ch)];
                            if(hc.frame==fi && !fear_tcq_mode){   // second pass of this frame: longest identical input prefix
                                const int m=std::min(n,hc.n); int st=0;
                                while(st<m && c.y[st]==hc.y[size_t(st)] && c.g[st]==hc.g[size_t(st)] && c.t[st]==hc.t[size_t(st)] && c.p[st]==hc.p[size_t(st)]) ++st;
                                c.start=st;
                            }
                            std::copy(c.y,c.y+n,hc.y.begin()); std::copy(c.g,c.g+n,hc.g.begin()); std::copy(c.t,c.t+n,hc.t.begin()); std::copy(c.p,c.p+n,hc.p.begin());
                            hc.n=n; hc.frame=fi;
                        }
                    }
                    lx_bwcc::TcqTrace& t0=tcq_tr[hf?1:0]; lx_bwcc::TcqTrace& t1=tcq_tr[hf?2:3];
                    {
                        const auto solve=[&](Ch& c,lx_bwcc::TcqTrace& trace){
                            if(c.n<=0) return;
                            if(c.dead && (fear_tcq_mode==0 || fear_tcq_mode==6)){   // dead bands present: trellis with the penalty
                                if(!fear_tcq_mode) for(int t=0;t<c.n;++t) c.price[t]=1.f;
                                lx_bwcc::g_tcq_eta=c.pen;
                                lx_bwcc::tcq_quantize_price(c.y,c.n,c.v,tcq_tab.data(),c.g,c.t,c.p,lam,trace,0,c.price);
                                lx_bwcc::g_tcq_eta=nullptr;
                                return;
                            }
                            if(!fear_tcq_mode) lx_bwcc::tcq_quantize(c.y,c.n,c.v,tcq_tab.data(),c.g,c.t,c.p,lam,trace,c.start);
                            else if(fear_tcq_mode==6){
                                // research: energy-aware trellis (low-rate hole suppression).
                                //  LX_TCQ_ETA      base reward eta (J -= eta*v^2), 0 = off (release)
                                //  LX_TCQ_ETA_MODE 0 constant | 1 background-weighted: eta_b = eta*min(1,(thr/mean|y|_b)^pw)
                                //  LX_TCQ_ETA_THR  mean |y| (half-step units) below which a band counts as hole-prone
                                //  LX_TCQ_ETA_FLO/FHI  band-centre frequency window
                                static const float eta0=[](){const char*p=::lxvoxel_release_env("LX_TCQ_ETA");return p?float(std::atof(p)):0.f;}();
                                static const float zp0=[](){const char*p=::lxvoxel_release_env("LX_TCQ_ZPEN");return p?float(std::atof(p)):0.f;}();
                                if(eta0!=0.f || zp0!=0.f){
                                    static const int emode=[](){const char*p=::lxvoxel_release_env("LX_TCQ_ETA_MODE");return p?std::atoi(p):0;}();
                                    static const float ethr=[](){const char*p=::lxvoxel_release_env("LX_TCQ_ETA_THR");return p?float(std::atof(p)):2.f;}();
                                    static const float epw=[](){const char*p=::lxvoxel_release_env("LX_TCQ_ETA_PW");return p?float(std::atof(p)):1.f;}();
                                    static const float eflo=[](){const char*p=::lxvoxel_release_env("LX_TCQ_ETA_FLO");return p?float(std::atof(p)):0.f;}();
                                    static const float efhi=[](){const char*p=::lxvoxel_release_env("LX_TCQ_ETA_FHI");return p?float(std::atof(p)):24000.f;}();
                                    static const std::array<float,ERB_BANDS> fcen=[](){ std::array<float,ERB_BANDS> f{}; double lo=0.;
                                        for(int b=0;b<ERB_BANDS;++b){ const double w=double(LX_ERB_WIDTH_2048[b]); f[b]=float((lo+0.5*w)*(24000.0/2048.0)); lo+=w; } return f; }();
                                    thread_local std::vector<float> eta; eta.assign(size_t(c.n),0.f);
                                    std::array<double,ERB_BANDS> sa{}; std::array<int,ERB_BANDS> cn{};
                                    for(int t=0;t<c.n;++t){ sa[c.band[t]]+=std::abs(c.y[t]); ++cn[c.band[t]]; }
                                    std::array<float,ERB_BANDS> eb{};
                                    for(int b=0;b<ERB_BANDS;++b){
                                        if(!cn[b] || fcen[b]<eflo || fcen[b]>=efhi){ eb[b]=0.f; continue; }
                                        const double m=sa[b]/cn[b];
                                        eb[b]=emode==1? float(eta0*std::min(1.0,std::pow(double(ethr)/std::max(m,1e-6),double(epw)))) : eta0;
                                    }
                                    for(int t=0;t<c.n;++t) eta[size_t(t)]=std::min(eb[c.band[t]],0.95f);
                                    // zero penalty uses the same band weighting, scaled by zp0/eta0 (or eta0:=1 shape if eta off)
                                    thread_local std::vector<float> zpv; zpv.assign(size_t(c.n),0.f);
                                    if(zp0!=0.f){ for(int b=0;b<ERB_BANDS;++b){ if(!cn[b] || fcen[b]<eflo || fcen[b]>=efhi){ eb[b]=0.f; continue; }
                                            const double m=sa[b]/cn[b]; eb[b]=emode==1? float(zp0*std::min(1.0,std::pow(double(ethr)/std::max(m,1e-6),double(epw)))) : zp0; }
                                        for(int t=0;t<c.n;++t) zpv[size_t(t)]=eb[c.band[t]]; lx_bwcc::g_tcq_zpen=zpv.data(); }
                                    if(eta0!=0.f){ for(int t=0;t<c.n;++t) (void)0; }
                                    lx_bwcc::g_tcq_eta=eta0!=0.f?eta.data():nullptr;
                                    lx_bwcc::tcq_quantize_price(c.y,c.n,c.v,tcq_tab.data(),c.g,c.t,c.p,lam,trace,0,c.price);
                                    lx_bwcc::g_tcq_eta=nullptr; lx_bwcc::g_tcq_zpen=nullptr;
                                } else lx_bwcc::tcq_quantize_price(c.y,c.n,c.v,tcq_tab.data(),c.g,c.t,c.p,lam,trace,c.start,c.price);
                            }
                            else lx_bwcc::tcq_quantize_fear(c.y,c.n,c.v,tcq_tab.data(),c.g,c.t,c.p,lam,trace,c.start,c.w,c.m,c.price);
                        };
                        solve(cs[0],t0); solve(cs[1],t1);
                    }
                    for(int ch=0;ch<2;++ch){ int32_t* q=ch?qB.data():qA.data(); const Ch& c=cs[ch]; for(int t=0;t<c.n;++t) q[c.bins[t]]=c.v[t]; }
                    return;
                }
                for(int ch=0;ch<2;++ch){
                    int32_t* q=ch?qB.data():qA.data();
                    for(int i=bw_edges[b0];i<bw_edges[b1];++i) q[i]=0;
                    const int n=lx_bwtile::gather(bw_geom,ch,b0,b1,bins,bandof);
                    for(int p=0;p<n;){
                        const int m=lx_bwtile::next_m(n-p),N=1<<m;
                        for(int t=0;t<N;++t) y[t]=bw_input(ch,bandof[p+t],bins[p+t]);
                        // Encoder-only soft threshold |y| -> max(|y|-delta,0) before the lattice
                        // search; delta in units of the equal-density scalar step det(L)^(1/N).
                        // delta = 0.05 is fitted to Zimtohrli on full songs (BW: -5.4 %,
                        // D: -1 % on the 5-song subset); not part of the bitstream.
                        static const bool union_on=[](){const char*p=::lxvoxel_release_env("LXR_UNION");return !p || std::atoi(p)!=0;}();
                        static const float dz_rel=[](){const char*p=::lxvoxel_release_env("LXR_DZREL");return p?float(std::atof(p)):0.05f;}();
                        alignas(32) float y0[64]; std::memcpy(y0,y,sizeof(float)*size_t(N));
                        { const float dz=dz_rel*float(std::exp2(-lx_lattice::equal_volume_log2(g_lattice_family)));
                          for(int t=0;t<N;++t){ const float a=std::fabs(y[t])-dz; y[t]=a>0.f?std::copysign(a,y[t]):0.f; } }
                        if(g_lattice_family==lx_lattice::PL){
                            // AAC/MP3 power-law quantiser on the unthresholded input
                            for(int t=0;t<N;++t){ static const float plo=[](){const char*p=::lxvoxel_release_env("LXR_PLOFS");return p?float(std::atof(p)):0.4054f;}(); const int32_t qi=int32_t(std::pow(std::fabs(y0[t]),0.75f)+plo); v[t]=lx_lattice::pl_rec(y0[t]<0.f?-qi:qi); }
                        }else if(!lx_bwq::quant_family(y,m,g_lattice_family,v)) throw std::runtime_error("BW lattice search failed");
                        bw_tfam[size_t(ch*K_LONG+bins[p])]=0;
                        if(lx_bwtile::has_union(bw_geom,m) && union_on){
                            // Union codebook L_m u 2D_N: nearest point of the union (the tile flag
                            // tells the decoder which lattice).  Dense, high-resolution tiles land
                            // on L_m (granular gain); sparse tiles land on 2D_N, which has no
                            // min-norm-2^(m/2) pattern errors on near-zero coordinates.
                            alignas(32) float h[64]; alignas(32) int32_t c2[64];
                            for(int t=0;t<N;++t) h[t]=y[t]*0.5f;
                            if(lx_bwtile::alt_family()==lx_lattice::Z){ for(int t=0;t<N;++t) c2[t]=2*int32_t(std::nearbyint(h[t])); }
                            else { lx_bwq::dn_nearest(h,N,c2); for(int t=0;t<N;++t) c2[t]*=2; }
                            float d1=0.f,d2=0.f; for(int t=0;t<N;++t){ const float e1=y0[t]-float(v[t]),e2=y0[t]-float(c2[t]); d1+=e1*e1; d2+=e2*e2; }
                            if(d2<d1){ std::memcpy(v,c2,sizeof(int32_t)*size_t(N)); for(int t=0;t<N;++t) bw_tfam[size_t(ch*K_LONG+bins[p+t])]=1; }
                        }
                        for(int t=0;t<N;++t) q[bins[p+t]]=v[t];
                        p+=N;
                    }
                }
                for(int i=bw_edges[ERB_BANDS];i<fr.k;++i){qA[i]=0;qB[i]=0;}
            };
            { int sg[ERB_BANDS][2]; const int ns=lx_bwtile::segments(bw_geom,sg); for(int si=0;si<ns;++si) bw_quantize_segment(sg[si][0],sg[si][1]); }

            // SFC/FEAR decision.  First materialize the decoder-faithful
            // baseline spectrum once.  SFC is then evaluated only in the top
            // eight FEAR bands.  The Lagrange price is derived from the current
            // frame's FEAR-weighted quantization error, so there is no hand-set
            // audibility threshold: a band is formed only when its FEAR error
            // reduction/rate trade beats the frame's present marginal RD cost.
            alignas(64) std::array<float,K_LONG> decL{},decR{},tmpL{},tmpR{};
            auto decode_q_baseline=[&](const auto& erb_dec,int bfrom){
                for(int b=bfrom;b<ERB_BANDS;++b){
                    const float delta=band_delta[b];
                    const int lo=erb_dec.edge[b],hi=erb_dec.edge[b+1];
                    if(b>=int(is_start[fi])){
                        const auto axis=intensity_axis_f(is_angle[fi][b]);
                        const float ct=axis.cosine,st=axis.sine;
                        for(int i=lo;i<hi;++i){const float ww=lx_warp_weight(b,i-lo,hi-lo);const float z=float(qA[i])*(delta*lx_lattice::rec_scale(g_lattice_family)/ww);decL[i]=ct*z;decR[i]=st*z;}
                    }else{
                        const bool refine=!indep_lr_hot && psq_enabled_hot && psq_detector_hot>=10 && bool(psq_mode[fi][b]);
                        const bool bms=indep_lr_hot?smode:(psq_enabled_hot?((psq_detector_hot>=10)?(refine?true:smode):bool(psq_mode[fi][b])):smode);
                        const float pg=indep_lr_hot?(bms?1.0f:lr_gain[fi][b]):(psq_enabled_hot?((psq_detector_hot>=10)?(refine?psq_side_gain(b):1.0f):(bms?psq_side_gain(b):1.0f)):1.0f);
                        const float dA=delta*pg*lx_lattice::rec_scale(g_lattice_family),dB=delta/pg*lx_lattice::rec_scale(g_lattice_family);
                        for(int i=lo;i<hi;++i){
                            const float ww=lx_warp_weight(b,i-lo,hi-lo); const float a=float(qA[i])*(dA/ww), bb=float(qB[i])*(dB/ww);
                            if(!bms){decL[i]=a;decR[i]=bb;}
                            else{decL[i]=(a+bb)*INV_SQRT2;decR[i]=(a-bb)*INV_SQRT2;}
                        }
                    }
                }
            };
            switch(fr.block){case BlockSize::Long2048:decode_q_baseline(eL,0);break;case BlockSize::Medium1024:decode_q_baseline(e1024,0);break;case BlockSize::Short512:decode_q_baseline(eS,0);break;case BlockSize::Micro256:decode_q_baseline(e256,0);break;}

            // Group-SGC: adjacent ERB pairs share one energy-preserving
            // Procrustes correction angle.  This amortizes the angle over two
            // bands while retaining local stereo geometry.  Default precision
            // is 3 bits; signalling is sparse at the group level.
            if(sgc_enabled_hot && smode){
                const auto sgc_apply=[&](const auto& erb_dec){
                    constexpr int AB=3;
                    const int maxb_sgc=std::min<int>(lx_sfc::SFC_FIRST_BAND,int(is_start[fi]));
                    const int ng=maxb_sgc/2;
                    for(int g=0;g<ng;++g){
                        const int b0=2*g,b1=b0+1;
                        const int lo=erb_dec.edge[b0],hi=erb_dec.edge[b1+1],nn=hi-lo;
                        if(nn<=0) continue;
                        double A=0.0,Bx=0.0,qE=0.0,d2sum=0.0;
                        for(int b=b0;b<=b1;++b){
                            const double db=band_delta_d[b];
                            const int blo=erb_dec.edge[b],bhi=erb_dec.edge[b+1];
                            d2sum += double(bhi-blo)*db*db;
                        }
                        for(int i=lo;i<hi;++i){
                            const double x=double(l[i]),y=double(r[i]),qx=double(decL[i]),qy=double(decR[i]);
                            A += x*qx+y*qy;
                            Bx += y*qx-x*qy;
                            qE += qx*qx+qy*qy;
                        }
                        double delta=std::atan2(Bx,A);
                        const double drms=std::sqrt(d2sum/double(std::max(1,nn)));
                        const double rmsq=std::sqrt(qE/double(std::max(1,nn)));
                        const double dmax=std::atan2(drms,std::max(rmsq,1e-30));
                        delta=std::clamp(delta,-dmax,dmax);
                        const int levels=1<<AB;
                        int qi=int(std::floor((delta/dmax+1.0)*0.5*levels)); qi=std::clamp(qi,0,levels-1);
                        const double dq=dmax*(-1.0+2.0*(double(qi)+0.5)/double(levels));
                        const double c=std::cos(dq),ss=std::sin(dq);
                        double c0=0.0,c1=0.0;
                        for(int i=lo;i<hi;++i){
                            const double x=l[i],y=r[i],qx=decL[i],qy=decR[i];
                            const double rx=c*qx-ss*qy,ry=ss*qx+c*qy;
                            const double e0x=x-qx,e0y=y-qy,e1x=x-rx,e1y=y-ry;
                            c0+=e0x*e0x+e0y*e0y; c1+=e1x*e1x+e1y*e1y;
                        }
                        const double gain=c0-c1;
                        const double bit_price=std::log(2.0)*c0/double(std::max(1,nn));
                        if(gain>bit_price*double(AB)){
                            sgc_side_bits+=uint64_t(AB); sgc_bands+=2;
                            sf_sgc_on[fi-beg][g]=1; sf_sgc_q[fi-beg][g]=uint8_t(qi);
                            for(int i=lo;i<hi;++i){const float qx=decL[i],qy=decR[i];decL[i]=float(c*qx-ss*qy);decR[i]=float(ss*qx+c*qy);}
                        }
                    }
                };
                switch(fr.block){case BlockSize::Long2048:sgc_apply(eL);break;case BlockSize::Medium1024:sgc_apply(e1024);break;case BlockSize::Short512:sgc_apply(eS);break;case BlockSize::Micro256:sgc_apply(e256);break;}
            }

            double max_log_a=-std::numeric_limits<double>::infinity();
            for(int b=0;b<ERB_BANDS;++b) max_log_a=std::max(max_log_a,double(cells[fi*ERB_BANDS+b].loga));
            const double tiny_sel=std::numeric_limits<double>::min();
            alignas(64) std::array<double,ERB_BANDS> aud_w{};
            for(int b=0;b<ERB_BANDS;++b)
                aud_w[b]=std::exp(double(cells[fi*ERB_BANDS+b].loga)-max_log_a);
            auto aud_cost=[&](double err,int b)->double{
                const double mask=std::max(double(statMask[fi][b]),tiny_sel);
                const double z=err/mask;
#if LX_SFC_SEL_MODE == 1
                return z;
#elif LX_SFC_SEL_MODE == 2
                return std::log1p(z);
#elif LX_SFC_SEL_MODE == 3
                return z/(1.0+z);
#elif LX_SFC_SEL_MODE == 4
                return z*(1.0+0.5*z);
#elif LX_SFC_SEL_MODE == 5
                return z*std::sqrt(1.0+z);
#elif LX_SFC_SEL_MODE == 6
                const double e=double(statEL[fi][b])+double(statER[fi][b]);
                const double occ=e/(e+mask+tiny_sel);
                return z*(0.5+0.5*occ);
#elif LX_SFC_SEL_MODE == 7
                { const double w=aud_w[b]; return w*err*(1.0+z); }
#elif LX_SFC_SEL_MODE == 8
                { const double w=aud_w[b]; return w*err*std::sqrt(1.0+z); }
#elif LX_SFC_SEL_MODE == 9
                { const double w=aud_w[b]; return w*err*(1.0+std::log1p(z)); }
#elif LX_SFC_SEL_MODE == 10
                { const double w=aud_w[b]; return w*err*(1.0+z/(1.0+z)); }
#elif LX_SFC_SEL_MODE == 14
                { const double w=aud_w[b]; return w*err*std::sqrt(1.0+z); }
#elif LX_SFC_SEL_MODE == 17 || LX_SFC_SEL_MODE == 18
                { const double w=aud_w[b]; return w*err*(1.0+z/(1.0+z)); }
#else
                const double w=aud_w[b];
                return w*err;
#endif
            };

            double weighted_qerr=0.0; double weighted_dims=0.0;
            std::array<double,lx_sfc::SFC_BANDS> base_dq{}, base_qtw{}, base_xe{};
            auto accum_qerr=[&](const auto& erb_dec){
                for(int b=0;b<lx_sfc::SFC_FIRST_BAND;++b){
                    const int lo=erb_dec.edge[b],hi=erb_dec.edge[b+1]; double de=0.0;
                    for(int i=lo;i<hi;++i){const double dl=double(l[i])-decL[i],dr=double(r[i])-decR[i];de+=dl*dl+dr*dr;}
                    weighted_qerr+=aud_cost(de,b); weighted_dims+=2.0*double(hi-lo);
                }
                for(int b=lx_sfc::SFC_FIRST_BAND;b<ERB_BANDS;++b){
                    const int lo=erb_dec.edge[b],hi=erb_dec.edge[b+1]; double de=0.0,qtw0=0.0,xe0=0.0;
                    for(int i=lo;i<hi;++i){const double xl=double(l[i]),xr=double(r[i]);const double dl=xl-decL[i],dr=xr-decR[i];const double e2=dl*dl+dr*dr;const double x2=xl*xl+xr*xr;de+=e2;qtw0+=e2*x2;xe0+=x2;}
                    const int j=b-lx_sfc::SFC_FIRST_BAND;base_dq[j]=de;base_qtw[j]=qtw0;base_xe[j]=xe0;
                    weighted_qerr+=aud_cost(de,b); weighted_dims+=2.0*double(hi-lo);
                }
            };
            switch(fr.block){case BlockSize::Long2048:accum_qerr(eL);break;case BlockSize::Medium1024:accum_qerr(e1024);break;case BlockSize::Short512:accum_qerr(eS);break;case BlockSize::Micro256:accum_qerr(e256);break;}
            double lambda=(2.0*LN2)*weighted_qerr/std::max(weighted_dims,1.0);
#if LX_SFC_SEL_MODE == 11
            lambda*=std::exp(sfc_frame_logmask[fi]-sfc_global_logmask);
#elif LX_SFC_SEL_MODE == 12 || LX_SFC_SEL_MODE == 14
            lambda*=std::exp(0.5*(sfc_frame_logmask[fi]-sfc_global_logmask));
#elif LX_SFC_SEL_MODE == 13 || LX_SFC_SEL_MODE == 17
            lambda*=std::exp(0.25*(sfc_frame_logmask[fi]-sfc_global_logmask));
#elif LX_SFC_SEL_MODE == 15
            lambda*=std::exp((1.0/3.0)*(sfc_frame_logmask[fi]-sfc_global_logmask));
#elif LX_SFC_SEL_MODE == 16
            lambda*=std::exp(0.4*(sfc_frame_logmask[fi]-sfc_global_logmask));
#elif LX_SFC_SEL_MODE == 18
            lambda*=std::exp(0.5*(sfc_frame_logmask[fi]-sfc_global_logmask));
#endif

            std::array<double,lx_sfc::SFC_BANDS> sfc_j{},sfc_fold_j{};
            std::array<uint8_t,lx_sfc::SFC_BANDS> sfc_gain{},sfc_tilt{};
            alignas(64) std::array<float,512> sfcBandL{},sfcBandR{},foldBandL{},foldBandR{};
            auto eval_sfc=[&](const auto& erb_dec){
                for(int j=0;j<lx_sfc::SFC_BANDS;++j){
                    const int b=lx_sfc::SFC_FIRST_BAND+j;
                    const int lo=erb_dec.edge[b],hi=erb_dec.edge[b+1];
                    const double gain_rms=std::sqrt((double(statEL[fi][b])+double(statER[fi][b]))/(2.0*double(fr.k)));
                    const uint8_t gq=lx_sfc::quantize_gain32_ac(float(gain_rms)); sfc_gain[j]=gq;
                    const float target_l2=lx_sfc::decode_gain32(gq)*std::sqrt(2.0f*float(fr.k));
                    lx_sfc::continue_stereo_band_eval(decL.data(),decR.data(),lo,hi,target_l2,uint32_t(fi),
                                                      sfcBandL.data(),sfcBandR.data());
                    const uint8_t tq=lx_sfc::select_spectral_tilt3(l+lo,r+lo,sfcBandL.data(),sfcBandR.data(),hi-lo,target_l2); sfc_tilt[j]=tq;
                    lx_sfc::apply_spectral_tilt3(sfcBandL.data(),sfcBandR.data(),0,hi-lo,target_l2,tq);
                    lx_sfc::apply_sfc_diffuse_guard(sfcBandL.data(),sfcBandR.data(),0,hi-lo,target_l2,tq,sfc_guard_exposure[j]);

                    // fSFC folding candidate. Source is the immediately preceding
                    // decoded ERB band. It is evaluated from the ordinary quantized
                    // baseline here; the subset search below forbids folding when
                    // that source band is itself replaced by SFC, thereby keeping
                    // the source explicitly quantized whenever folding needs it.
                    {
                        // Folding only reads the immediately preceding reconstructed
                        // slice.  Write the candidate directly into local scratch;
                        // copying the complete spectrum for every candidate is unnecessary.
                        lx_sfc::fold_stereo_band_to(decL.data(),decR.data(),lo,hi,target_l2,
                                                    foldBandL.data(),foldBandR.data());
                    }
                    const double dq=base_dq[j]; double ds=0.0;
                    const double qtw=base_qtw[j],xe=base_xe[j]; double stw=0.0;
                    double q4=0.0,s4=0.0; const double nd=2.0*double(hi-lo);
                    for(int i=lo;i<hi;++i){const double xl=double(l[i]),xr=double(r[i]);const int bi=i-lo;const double sl=xl-sfcBandL[bi],sr=xr-sfcBandR[bi];const double se=sl*sl+sr*sr;ds+=se;const double x2=xl*xl+xr*xr;stw+=se*x2;s4+=sl*sl*sl*sl+sr*sr*sr*sr;}
                    double cq=aud_cost(dq,b), cs=aud_cost(ds,b);
#if LX_SFC_TONE_MODE == 1
                    // Target-energy-weighted error.  Mean weight is exactly one,
                    // so isolated energetic spectral lines receive proportionally
                    // more protection without an absolute threshold.
                    { const double norm=nd/std::max(xe,tiny_sel);
                      cq=aud_cost(qtw*norm,b); cs=aud_cost(stw*norm,b); }
#elif LX_SFC_TONE_MODE == 2
                    // Equal blend of ordinary FEAR error and target-energy-weighted
                    // FEAR error; both terms have identical physical units.
                    { const double norm=nd/std::max(xe,tiny_sel);
                      const double tq=aud_cost(qtw*norm,b), ts=aud_cost(stw*norm,b);
                      cq=std::sqrt(std::max(cq,tiny_sel)*std::max(tq,tiny_sel));
                      cs=std::sqrt(std::max(cs,tiny_sel)*std::max(ts,tiny_sel)); }
#elif LX_SFC_TONE_MODE == 3
                    // L4-equivalent concentrated-error energy: equals L2 for a
                    // uniform error field and rises when error collapses into peaks.
                    { const double tq=std::sqrt(std::max(q4*nd,tiny_sel));
                      const double ts=std::sqrt(std::max(s4*nd,tiny_sel));
                      cq=aud_cost(tq,b); cs=aud_cost(ts,b); }
#elif LX_SFC_TONE_MODE == 4
                    // Geometric mean of ordinary and concentrated-error FEAR costs.
                    { const double tq=aud_cost(std::sqrt(std::max(q4*nd,tiny_sel)),b);
                      const double ts=aud_cost(std::sqrt(std::max(s4*nd,tiny_sel)),b);
                      cq=std::sqrt(std::max(cq,tiny_sel)*std::max(tq,tiny_sel));
                      cs=std::sqrt(std::max(cs,tiny_sel)*std::max(ts,tiny_sel)); }
#elif LX_SFC_TONE_MODE == 5
                    // Combine target salience and concentrated-error protection.
                    { const double norm=nd/std::max(xe,tiny_sel);
                      const double tq=aud_cost(qtw*norm,b);
                      const double ts=aud_cost(stw*norm,b);
                      const double pq=aud_cost(std::sqrt(std::max(q4*nd,tiny_sel)),b);
                      const double ps=aud_cost(std::sqrt(std::max(s4*nd,tiny_sel)),b);
                      cq=std::cbrt(std::max(cq,tiny_sel)*std::max(tq,tiny_sel)*std::max(pq,tiny_sel));
                      cs=std::cbrt(std::max(cs,tiny_sel)*std::max(ts,tiny_sel)*std::max(ps,tiny_sel)); }
#elif LX_SFC_TONE_MODE >= 6 && LX_SFC_TONE_MODE <= 11
                    // Convex salience blend: protect energetic target lines while
                    // retaining the established FEAR band distortion as anchor.
                    { const double norm=nd/std::max(xe,tiny_sel);
                      const double tq=aud_cost(qtw*norm,b), ts=aud_cost(stw*norm,b);
#if LX_SFC_TONE_MODE == 6
                      constexpr double a=0.25;
#elif LX_SFC_TONE_MODE == 7
                      constexpr double a=0.50;
#elif LX_SFC_TONE_MODE == 8
                      constexpr double a=0.75;
#elif LX_SFC_TONE_MODE == 9
                      constexpr double a=0.40;
#elif LX_SFC_TONE_MODE == 10
                      constexpr double a=0.60;
#else
                      const double a=1.0/(1.0+std::exp(sfc_frame_logmask[fi]-sfc_global_logmask));
#endif
                      cq=(1.0-a)*cq+a*tq; cs=(1.0-a)*cs+a*ts; }
#endif
                    const size_t ci=fi*ERB_BANDS+b;
                    const double rfull=double(cells[ci].bpc)*double(cells[ci].dim);
                    // SFC may only claim the rate above the tonal-audibility
                    // guard as savings.  Protected shape bits are not fungible:
                    // they exist precisely because the source is both exposed
                    // and structured.  For masked/diffuse texture guard=0 and
                    // the original SFC RD decision is recovered exactly.
                    const double rguard=double(hf_guard_bpc[ci])*double(cells[ci].dim);
                    double rsavable=std::max(0.0,rfull-rguard);
                    // Same structural-deficit variable also governs whether SFC
                    // may claim true-shape rate as savings.  If the pilot RD
                    // point predicts an unresolved tonal object, continuation
                    // cannot freely consume those shape bits.
                    if(fear_deficit_sfc!=0.0){
                        const double q=std::max(0.0,double(statFearTonal[fi][b]));
                        const double h=q*std::exp(-rd_beta[ci]*double(cells[ci].bpc));
                        rsavable /= (1.0+fear_deficit_sfc*h);
                    }

                    // LX-FEAR SFC gate (frozen production formula).
                    // Structured/tonal bands are allowed to claim progressively
                    // less D_N rate as SFC savings.  The C1 smoothstep keeps the
                    // gate continuous at both endpoints and leaves diffuse texture
                    // essentially unchanged.
                    const double tau0=std::clamp(rd_tau[ci],0.0,1.0);
                    const double lp=(line_use&2)?std::clamp(line_psi[ci],0.0,1.0):0.0;
                    const double tau=1.0-(1.0-tau0)*(1.0-lp);
                    // production: SFC may claim savings only to the degree
                    // that the source is simultaneously diffuse in the established
                    // band-tonality metric and free of a persistent exposed line.
                    // D=(1-tau)(1-L) is a continuous diffuse probability; D^2 is
                    // the joint two-factor confidence that parametric continuation
                    // is appropriate rather than true shape quantization.
                    const double diffuse=(1.0-tau0)*(1.0-lp);
                    rsavable *= diffuse*diffuse;
                    // CPM has first claim on tonal bits. SFC can only claim the
                    // unprotected complement of the already-reserved CPM utility.
                    if(cpm_protect_formula>0){
                        const double pg=std::max(0.0,cpm_protect[ci]);
                        rsavable *= std::exp(-pg);
                    }

                    // Relative line-survival RD term. Compare SFC and the actual
                    // D_n reconstruction at the strongest source line in log
                    // amplitude. The term is zero when both preserve the line
                    // equally and positive only when SFC damages it more.
                    const double dfline=double(SR)/(2.0*double(fr.k));
                    const int ipline=std::clamp(int(std::floor(double(statLinePeakFreq[fi][b])/dfline)),lo,hi-1);
                    const int biline=ipline-lo;
                    const double atline=std::hypot(double(l[ipline]),double(r[ipline]));
                    const double aqline=std::hypot(double(decL[ipline]),double(decR[ipline]));
                    const double asline=std::hypot(double(sfcBandL[biline]),double(sfcBandR[biline]));
                    const double lq=std::log((aqline+tiny_sel)/(atline+tiny_sel));
                    const double ls=std::log((asline+tiny_sel)/(atline+tiny_sel));
                    const double line_cost=lp*std::max(cq,tiny_sel)*(ls*ls-lq*lq);
                    // v0.15 pSFC/fSFC syntax. Gain + the one mode bit are common.
                    // Prediction additionally needs AR(2)+tilt; folding does not.
                    const double psfc_bits=double(lx_sfc::SFC_GAIN_BITS + 1 + 2*lx_sfc::SFC_AR_BITS + lx_sfc::SFC_TILT_BITS);
                    const double fsfc_bits=double(lx_sfc::SFC_GAIN_BITS + 1);
                    sfc_j[j]=(cs-cq)+line_cost+lambda*(psfc_bits-rsavable);

                    double dfs=0.0,ftw=0.0,f4=0.0;
                    for(int i=lo;i<hi;++i){
                        const double xl=double(l[i]),xr=double(r[i]); const int bi=i-lo;
                        const double fl=xl-double(foldBandL[bi]),frx=xr-double(foldBandR[bi]);
                        const double fe=fl*fl+frx*frx, x2=xl*xl+xr*xr;
                        dfs+=fe; ftw+=fe*x2; f4+=fl*fl*fl*fl+frx*frx*frx*frx;
                    }
                    double cf=aud_cost(dfs,b);
#if LX_SFC_TONE_MODE == 1
                    { const double norm=nd/std::max(xe,tiny_sel); cf=aud_cost(ftw*norm,b); }
#elif LX_SFC_TONE_MODE == 2
                    { const double norm=nd/std::max(xe,tiny_sel); const double tf=aud_cost(ftw*norm,b); cf=std::sqrt(std::max(cf,tiny_sel)*std::max(tf,tiny_sel)); }
#elif LX_SFC_TONE_MODE == 3
                    cf=aud_cost(std::sqrt(std::max(f4*nd,tiny_sel)),b);
#elif LX_SFC_TONE_MODE == 4
                    { const double tf=aud_cost(std::sqrt(std::max(f4*nd,tiny_sel)),b); cf=std::sqrt(std::max(cf,tiny_sel)*std::max(tf,tiny_sel)); }
#elif LX_SFC_TONE_MODE == 5
                    { const double norm=nd/std::max(xe,tiny_sel); const double tf=aud_cost(ftw*norm,b); const double pf=aud_cost(std::sqrt(std::max(f4*nd,tiny_sel)),b); cf=std::cbrt(std::max(cf,tiny_sel)*std::max(tf,tiny_sel)*std::max(pf,tiny_sel)); }
#elif LX_SFC_TONE_MODE >= 6 && LX_SFC_TONE_MODE <= 11
                    { const double norm=nd/std::max(xe,tiny_sel); const double tf=aud_cost(ftw*norm,b);
#if LX_SFC_TONE_MODE == 6
                      constexpr double af=0.25;
#elif LX_SFC_TONE_MODE == 7
                      constexpr double af=0.50;
#elif LX_SFC_TONE_MODE == 8
                      constexpr double af=0.75;
#elif LX_SFC_TONE_MODE == 9
                      constexpr double af=0.40;
#elif LX_SFC_TONE_MODE == 10
                      constexpr double af=0.60;
#else
                      const double af=1.0/(1.0+std::exp(sfc_frame_logmask[fi]-sfc_global_logmask));
#endif
                      cf=(1.0-af)*cf+af*tf; }
#endif
                    const double afline=std::hypot(double(foldBandL[biline]),double(foldBandR[biline]));
                    const double lf=std::log((afline+tiny_sel)/(atline+tiny_sel));
                    const double fold_line_cost=lp*std::max(cq,tiny_sel)*(lf*lf-lq*lq);
                    sfc_fold_j[j]=(cf-cq)+fold_line_cost+lambda*(fsfc_bits-rsavable);

                    // exact line-survival feasibility constraint for SFC.
                    // A persistent exposed line is not fungible with diffuse band energy.
                    // rho(s)=exp(-alpha*s/(1-s)) is a continuous relative-amplitude
                    // error envelope: rho->infinity-equivalent/no constraint as s->0,
                    // rho->0 as s->1.  If formed SFC violates the envelope at the
                    // strongest source line, the SFC representation is infeasible.
                    constexpr bool sfc_survive=false;
                    if(sfc_survive){
                        const double sa=std::clamp(line_psi[ci],0.0,1.0);
                        constexpr double aa=0.75;
                        const double rho=std::exp(-aa*sa/(1.0-sa+std::numeric_limits<double>::epsilon()));
                        const double df=double(SR)/(2.0*double(fr.k));
                        const int ip=std::clamp(int(std::floor(double(statLinePeakFreq[fi][b])/df)),lo,hi-1);
                        const int bi=ip-lo;
                        const double at=std::hypot(double(l[ip]),double(r[ip]));
                        const double ah=std::hypot(double(sfcBandL[bi]),double(sfcBandR[bi]));
                        const double rel=std::fabs(ah-at)/std::max(at,std::numeric_limits<double>::min());
                        if(rel>rho) sfc_j[j]=std::numeric_limits<double>::infinity();
                    }
                }
            };
            switch(fr.block){case BlockSize::Long2048:eval_sfc(eL);break;case BlockSize::Medium1024:eval_sfc(e1024);break;case BlockSize::Short512:eval_sfc(eS);break;case BlockSize::Micro256:eval_sfc(e256);break;}

            // Exact subset RD search. The objective has only one-bit memory:
            // fSFC for band b is legal iff b-1 stays direct.  Dynamic programming
            // therefore solves the same k-of-8 problem in O(B*K) instead of
            // enumerating all 255 subsets.
            struct SfcSubsetState { double cost; uint8_t mask; };
            constexpr double INF=std::numeric_limits<double>::infinity();
            std::array<std::array<SfcSubsetState,2>,lx_sfc::SFC_MAX_ACTIVE+1> dp{}, next{};
            for(auto& row:dp) for(auto& v:row) v={INF,0};
            dp[0][0]={0.0,0};
            for(int band=0;band<lx_sfc::SFC_BANDS;++band){
                for(auto& row:next) for(auto& v:row) v={INF,0};
                for(int k=0;k<=lx_sfc::SFC_MAX_ACTIVE;++k){
                    for(int prev=0;prev<2;++prev){
                        const auto cur=dp[k][prev]; if(!std::isfinite(cur.cost)) continue;
                        // Keep this band direct. This also restores fold eligibility
                        // for the following band.
                        if(cur.cost<next[k][0].cost) next[k][0]=cur;
                        if(k==lx_sfc::SFC_MAX_ACTIVE) continue;
                        const bool source_direct=(band==0)||(prev==0);
                        const double selected_cost=(source_direct && sfc_fold_j[band]<sfc_j[band])?sfc_fold_j[band]:sfc_j[band];
                        const SfcSubsetState take{cur.cost+selected_cost,uint8_t(cur.mask|(1u<<band))};
                        if(take.cost<next[k+1][1].cost) next[k+1][1]=take;
                    }
                }
                dp=next;
            }
            uint8_t best_mask=0; double best_j=0.0;
            for(int k=1;k<=lx_sfc::SFC_MAX_ACTIVE;++k){
                for(int prev=0;prev<2;++prev){
                    if(!std::isfinite(dp[k][prev].cost)) continue;
                    const double total=dp[k][prev].cost+lambda*double(lx_sfc::sfc_subset_bits(k));
                    if(total<best_j){best_j=total;best_mask=dp[k][prev].mask;}
                }
            }
            { static const bool sfc_off=[](){const char* p=::lxvoxel_release_env("LX_SFC_DISABLE");return p && std::atoi(p)!=0;}(); if(sfc_off) best_mask=0; }
            std::array<uint8_t,lx_sfc::SFC_BANDS> sfc_mode{};
            for(int bb=0;bb<lx_sfc::SFC_BANDS;++bb) if(best_mask&(1u<<bb)){
                const bool source_direct=(bb==0)||((best_mask&(1u<<(bb-1)))==0);
                sfc_mode[bb]=uint8_t(source_direct && sfc_fold_j[bb]<sfc_j[bb]);
            }

            SfcFrameDecision fd{}; fd.mask=best_mask; fd.gain=sfc_gain; fd.tilt=sfc_tilt; fd.mode=sfc_mode;
            if(best_mask){
                const int k=std::popcount(unsigned(best_mask));
                int payload_bits=lx_sfc::sfc_subset_bits(k);
                for(int j=0;j<lx_sfc::SFC_BANDS;++j) if(best_mask&(1u<<j))
                    payload_bits += lx_sfc::SFC_GAIN_BITS + 1 + (fd.mode[j] ? 0 : (2*lx_sfc::SFC_AR_BITS + lx_sfc::SFC_TILT_BITS));
                fd.nbits=uint16_t(payload_bits);
                auto fit_ar_side=[&](const auto& erb_ar){
                    for(int j=0;j<lx_sfc::SFC_BANDS;++j) if((best_mask&(1u<<j)) && !fd.mode[j]){
                        const int b=lx_sfc::SFC_FIRST_BAND+j;
                        const int lo=erb_ar.edge[b],hi=erb_ar.edge[b+1];
                        const auto aq=lx_sfc::fit_shared_ar2_q(l+lo,r+lo,hi-lo);
                        fd.ar_k1[j]=aq.k1; fd.ar_k2[j]=aq.k2;
                    }
                };
                switch(fr.block){case BlockSize::Long2048:fit_ar_side(eL);break;case BlockSize::Medium1024:fit_ar_side(e1024);break;case BlockSize::Short512:fit_ar_side(eS);break;case BlockSize::Micro256:fit_ar_side(e256);break;}
            }
            sf_sfc[fi-beg]=fd;
            // Advance the guard state only after this frame's SFC subset has been
            // fixed.  Inactive bands break the consecutive exposure run exactly.
            const double sfc_frame_support=double(fr.k)/double(K_LONG);
            for(int gj=0;gj<lx_sfc::SFC_BANDS;++gj)
                sfc_diffuse_exposure[gj]=(best_mask&(1u<<gj))?(sfc_guard_exposure[gj]+sfc_frame_support):0.0;


            // Final decoder-synchronous SFC spectrum: selected bands are formed
            // in ascending frequency order, so a formed lower neighbor becomes
            // valid local context for the next formed band exactly as in decode.
            // SFC owns its bands: re-tile only the HF segment on the final
            // geometry and refresh its decoder-faithful baseline.  The low
            // segment [0,HF0) and its SGC rotation are untouched.
            if(best_mask){
                bw_geom.sfc_mask=best_mask;
                { int sg[ERB_BANDS][2]; const int ns=lx_bwtile::segments(bw_geom,sg); for(int si=0;si<ns;++si) if(sg[si][0]>=lx_bwtile::HF0) bw_quantize_segment(sg[si][0],sg[si][1]); }
                switch(fr.block){case BlockSize::Long2048:decode_q_baseline(eL,lx_bwtile::HF0);break;case BlockSize::Medium1024:decode_q_baseline(e1024,lx_bwtile::HF0);break;case BlockSize::Short512:decode_q_baseline(eS,lx_bwtile::HF0);break;case BlockSize::Micro256:decode_q_baseline(e256,lx_bwtile::HF0);break;}
            }
            tmpL=decL; tmpR=decR;
            auto apply_sfc=[&](const auto& erb_dec){
                // same S=U*C*E*K*T*P router and same transmitted IFC
                // syntax, but evaluate each candidate analytically.  The old R52
                // path rebuilt/renormalized 64 full bands and re-evaluated their
                // residuals.  Here one candidate needs a single fused dot-product
                // pass; all post-normalization distortion follows from quadratic
                // forms.  No signal-dependent branch exists in that inner pass.
                for(int j=0;j<lx_sfc::SFC_BANDS;++j){
                    if(!(best_mask&(1u<<j))) continue;
                    const int b=lx_sfc::SFC_FIRST_BAND+j,lo=erb_dec.edge[b],hi=erb_dec.edge[b+1],n=hi-lo;
                    const float target_l2=lx_sfc::decode_gain32(sfc_gain[j])*std::sqrt(2.0f*float(fr.k));
                    if(fd.mode[j]){
                        const int sb=b-1; const int slo=erb_dec.edge[sb],shi=erb_dec.edge[sb+1];
                        lx_sfc::fold_stereo_band(tmpL.data(),tmpR.data(),slo,shi,lo,hi,target_l2);
                    }else lx_sfc::continue_stereo_band_guided(tmpL.data(),tmpR.data(),lo,hi,target_l2,uint32_t(fi),fd.ar_k1[j],fd.ar_k2[j]);
                    if(!fd.mode[j]){
                        lx_sfc::apply_spectral_tilt3(tmpL.data(),tmpR.data(),lo,hi,target_l2,fd.tilt[j]);
                        lx_sfc::apply_sfc_diffuse_guard(tmpL.data(),tmpR.data(),lo,hi,target_l2,fd.tilt[j],sfc_guard_exposure[j]);
                    }

                    double ds=0.0,stw=0.0,s4=0.0,xe=0.0;
                    double eL=0.0,eR=0.0,xs=0.0,wx2=0.0,ws2=0.0,wxs=0.0;
                    for(int i=lo;i<hi;++i){
                        const double xl=double(l[i]),xr=double(r[i]);
                        const double sl=double(tmpL[i]),sr=double(tmpR[i]);
                        const double dl=xl-sl,dr=xr-sr,e2=dl*dl+dr*dr,x2=xl*xl+xr*xr;
                        ds+=e2; stw+=e2*x2; s4+=dl*dl*dl*dl+dr*dr*dr*dr; xe+=x2;
                        eL+=sl*sl; eR+=sr*sr; xs+=xl*sl+xr*sr;
                        wx2+=x2*x2; ws2+=x2*(sl*sl+sr*sr); wxs+=x2*(xl*sl+xr*sr);
                    }
                    const double nd=2.0*double(std::max(n,1));
                    auto local_cost=[&](double err,double tw)->double{
                        double c0=aud_cost(err,b);
#if LX_SFC_TONE_MODE == 2
                        const double norm=nd/std::max(xe,tiny_sel);
                        c0=std::sqrt(std::max(c0,tiny_sel)*std::max(aud_cost(tw*norm,b),tiny_sel));
#endif
                        return c0;
                    };
                    const double cbase=local_cost(ds,stw);
                    // Exact zero-risk pre-gate for the U*C*E*K*T*P router.
                    // Since gain=cbase-candidate_cost and candidate_cost>=0,
                    // best_gain <= cbase. Therefore the final score is bounded by
                    // cbase*E*K*T*P/(lambda*R). If that bound is <=1, no IFC
                    // candidate can possibly activate and the 64-state search is
                    // mathematically unnecessary.
                    const double maskE=std::max(double(statMask[fi][b]),tiny_sel);
                    const double z=ds/maskE;
                    const double E=z/(1.0+z);
                    const double denomK=std::max(nd*s4,tiny_sel);
                    const double K=std::clamp(1.0-(ds*ds)/denomK,0.0,1.0);
                    const size_t lci=fi*ERB_BANDS+b;
                    const double T0=std::clamp(rd_tau[lci],0.0,1.0), Lp=(line_use&4)?std::clamp(line_psi[lci],0.0,1.0):0.0;
                    const double T=1.0-(1.0-T0)*(1.0-Lp);
                    const auto band_energy=[&](size_t f)->double{return double(statEL[f][b])+double(statER[f][b]);};
                    const size_t fp=(fi>0)?fi-1:fi, fn=(fi+1<plan.size())?fi+1:fi;
                    const double ec=band_energy(fi),ep=band_energy(fp),enx=band_energy(fn);
                    const auto sim=[&](double a,double bb)->double{return 2.0*std::sqrt(std::max(a,0.0)*std::max(bb,0.0))/(a+bb+tiny_sel);};
                    const double P=std::sqrt(std::clamp(sim(ep,ec),0.0,1.0)*std::clamp(sim(ec,enx),0.0,1.0));
                    const double route_factor=E*K*T*P;
                    if(cbase*route_factor <= lambda*double(lx_sfc::SFC_IFC_PAYLOAD_BITS)) continue;
                    const double es=eL+eR+2.0*tiny_sel;
                    const float wLf=float(std::sqrt((eL+tiny_sel)/es)),wRf=float(std::sqrt((eR+tiny_sel)/es));
                    const double g=double(target_l2), g2=g*g;
                    alignas(64) float rvb[512],svb[512],wrvb[512],wsvb[512],x2b[512];
                    for(int ii=0;ii<n;++ii){
                        const int i=lo+ii; const float xl=l[i],xr=r[i],sl=tmpL[i],sr=tmpR[i];
                        const float x2=xl*xl+xr*xr, sv0=sl*wLf+sr*wRf, rv0=(xl-sl)*wLf+(xr-sr)*wRf;
                        rvb[ii]=rv0; svb[ii]=sv0; wrvb[ii]=x2*rv0; wsvb[ii]=x2*sv0; x2b[ii]=x2;
                    }
                    const auto& ab = fr.block==BlockSize::Long2048 ? g_tables.ifcL[j]
                                   : fr.block==BlockSize::Medium1024 ? g_tables.ifc1024[j]
                                   : fr.block==BlockSize::Short512 ? g_tables.ifcS[j]
                                                                    : g_tables.ifc256[j];
                    double best_gain=0.0; uint8_t bm=0,bp=0,bq=0;
                    for(uint8_t m=0;m<lx_sfc::SFC_IFC_FILTERS;++m){
                        for(uint8_t pp=0;pp<lx_sfc::SFC_IFC_POSITIONS;++pp){
                            const size_t off=size_t(m*lx_sfc::SFC_IFC_POSITIONS+pp)*size_t(n);
                            const float* atom=ab.a.data()+off; const float* atom2=ab.a2.data()+off;
                            float rvf=0.0f,svf=0.0f,wrvf=0.0f,wsvf=0.0f,wv2f=0.0f;
#if defined(__AVX2__)
                            __m256 vr=_mm256_setzero_ps(),vs=_mm256_setzero_ps(),vwr=_mm256_setzero_ps(),vws=_mm256_setzero_ps(),vv2=_mm256_setzero_ps();
                            int ii=0; for(;ii+8<=n;ii+=8){
                                const __m256 a=_mm256_loadu_ps(atom+ii),a2=_mm256_loadu_ps(atom2+ii);
                                vr=_mm256_fmadd_ps(a,_mm256_load_ps(rvb+ii),vr);
                                vs=_mm256_fmadd_ps(a,_mm256_load_ps(svb+ii),vs);
                                vwr=_mm256_fmadd_ps(a,_mm256_load_ps(wrvb+ii),vwr);
                                vws=_mm256_fmadd_ps(a,_mm256_load_ps(wsvb+ii),vws);
                                vv2=_mm256_fmadd_ps(a2,_mm256_load_ps(x2b+ii),vv2);
                            }
                            auto hsum8=[](__m256 v){__m128 lo=_mm256_castps256_ps128(v),hi=_mm256_extractf128_ps(v,1);__m128 x=_mm_add_ps(lo,hi);x=_mm_hadd_ps(x,x);x=_mm_hadd_ps(x,x);return _mm_cvtss_f32(x);};
                            rvf=hsum8(vr);svf=hsum8(vs);wrvf=hsum8(vwr);wsvf=hsum8(vws);wv2f=hsum8(vv2);
                            for(;ii<n;++ii){const float a=atom[ii];rvf+=a*rvb[ii];svf+=a*svb[ii];wrvf+=a*wrvb[ii];wsvf+=a*wsvb[ii];wv2f+=atom2[ii]*x2b[ii];}
#else
                            for(int ii=0;ii<n;++ii){const float a=atom[ii];rvf+=a*rvb[ii];svf+=a*svb[ii];wrvf+=a*wrvb[ii];wsvf+=a*wsvb[ii];wv2f+=atom2[ii]*x2b[ii];}
#endif
                            const double rv=double(rvf),sv=double(svf),xv=sv+rv,wsv=double(wsvf),wxv=wsv+double(wrvf),wv2=double(wv2f);
                            const uint8_t qa=lx_sfc::quantize_ifc_amp3(rv/std::max(g,tiny_sel));
                            const double A=double(lx_sfc::decode_ifc_amp3(qa))*g;
                            const double eu=eL+eR+2.0*A*sv+A*A;
                            const double sc=g/std::sqrt(std::max(eu,tiny_sel));
                            const double di=xe+g2-2.0*sc*(xs+A*xv);
                            const double yWy=sc*sc*(ws2+2.0*A*wsv+A*A*wv2);
                            const double twi=wx2+yWy-2.0*sc*(wxs+A*wxv);
                            const double gain=cbase-local_cost(std::max(di,0.0),std::max(twi,0.0));
                            if(gain>best_gain){best_gain=gain;bm=m;bp=pp;bq=qa;}
                        }
                    }
                    const double C=std::clamp(best_gain/std::max(cbase,tiny_sel),0.0,1.0);
                    const double U=best_gain/(lambda*double(lx_sfc::SFC_IFC_PAYLOAD_BITS)+tiny_sel);
                    const double score=U*C*route_factor;
                    if(score>1.0){
                        fd.ifc_on[j]=1;fd.ifc_mode[j]=bm;fd.ifc_pos[j]=bp;fd.ifc_amp[j]=bq;
                        lx_sfc::apply_ifc_band(tmpL.data(),tmpR.data(),lo,hi,target_l2,bm,bp,bq);
                        fd.nbits=uint16_t(fd.nbits+lx_sfc::SFC_IFC_PAYLOAD_BITS);
                    }
                }
            };
            switch(fr.block){case BlockSize::Long2048:apply_sfc(eL);break;case BlockSize::Medium1024:apply_sfc(e1024);break;case BlockSize::Short512:apply_sfc(eS);break;case BlockSize::Micro256:apply_sfc(e256);break;}

            // R196 research: once FEAR replaces an HF band with pSFC/fSFC,
            // the ordinary Direct-Dn shape is no longer part of the decoder
            // reconstruction.  Remove those discarded symbols before entropy
            // coding.  Precision-Dn, when enabled below, repopulates only the
            // residual coordinates whose RD utility justifies their rate.
            {
                const auto& ed=edges_for(fr.block);
                for(int j=0;j<lx_sfc::SFC_BANDS;++j){
                    if(!(best_mask&(1u<<j))) continue;
                    const int b=lx_sfc::SFC_FIRST_BAND+j;
                    for(int i=ed[b];i<ed[b+1];++i){qA[i]=0;qB[i]=0;}
                }
            }
            // IFC decisions are made during decoder-synchronous sequential SFC
            // formation; publish the completed decision only after that pass.
            sf_sfc[fi-beg]=fd;

#if LX_PREC_RES_MODE > 0
            // Precision-Dn: coefficient-domain sparse enhancement over SFC.
            // SFC remains the base at every coefficient.  Encoder-selected
            // correction coordinates from *all* SFC bands in this frame are
            // gathered into one normalized vector, quantized jointly on D_N,
            // then scattered back.  q==0 means pure SFC; q!=0 is both the
            // implicit sparse position map and the lattice correction value.
            // No band is switched from SFC to Precision and no explicit mask is
            // transmitted.
            auto precision_dn_frame=[&](const auto& erb_dec){
                struct Cand{
                    double utility;
                    double red_cost;
                    double rate;
                    float u;       // residual coordinate normalized by pdelta
                    float pdelta;
                    int i;
                    int b;
                    uint8_t axis;  // 0=A, 1=B in decoder quantizer basis
                };
                std::vector<Cand> cand;
                cand.reserve(size_t(fr.coded_bins));

                // Start with no Precision symbols in every SFC-active band.
                for(int j=0;j<lx_sfc::SFC_BANDS;++j){
                    if(!(best_mask&(1u<<j))) continue;
                    const int b=lx_sfc::SFC_FIRST_BAND+j;
                    for(int i=erb_dec.edge[b];i<erb_dec.edge[b+1];++i){qA[i]=0;qB[i]=0;}
                }

                for(int j=0;j<lx_sfc::SFC_BANDS;++j){
                    if(!(best_mask&(1u<<j))) continue;
                    // q=0 is an exact ZERO SFC state.  It intentionally carries
                    // no Precision anchors: otherwise the zero state would no
                    // longer mean zero and ultra-low HF could be re-excited.
                    if(sfc_gain[j]==0) continue;
                    const int b=lx_sfc::SFC_FIRST_BAND+j,lo=erb_dec.edge[b],hi=erb_dec.edge[b+1];
                    const int nch=(b>=int(is_start[fi]))?1:2;
                    const int sk=int(delta_scale[fi*ERB_BANDS+b]);
                    const float qdelta=delta_code_f[std::clamp(sk,0,480)];
#if LX_PREC_RES_MODE == 2 || LX_PREC_RES_MODE == 6
                    const float pdelta=0.5f*qdelta;
#elif LX_PREC_RES_MODE == 3
                    const float pdelta=0.25f*qdelta;
#elif LX_PREC_RES_MODE == 4
                    const float pdelta=2.0f*qdelta;
#else
                    const float pdelta=qdelta;
#endif
                    const auto axis=(nch==1)?intensity_axis_f(is_angle[fi][b]):IntensityAxisF{1.0f,0.0f};
                    const float ct=axis.cosine,st=axis.sine;
                    const double band_e=std::max(double(statEL[fi][b])+double(statER[fi][b]),tiny_sel);
                    const double nd=2.0*double(hi-lo);
                    const double rfull=double(cells[fi*ERB_BANDS+b].bpc)*double(cells[fi*ERB_BANDS+b].dim);
                    const double rcoord=rfull/double(std::max(1,nch*(hi-lo)));

                    for(int i=lo;i<hi;++i){
                        const float el=l[i]-tmpL[i], er=r[i]-tmpR[i];
                        const double x2=double(l[i])*l[i]+double(r[i])*r[i];
                        const double sal=std::sqrt(std::max(nd*x2/band_e,tiny_sel));
                        float aerr,berr=0.f;
                        if(nch==1) aerr=ct*el+st*er;
                        else if(!smode){aerr=el;berr=er;}
                        else{aerr=(el+er)*INV_SQRT2;berr=(el-er)*INV_SQRT2;}

                        const auto push_axis=[&](float e,uint8_t axis){
                            const int32_t qs=int32_t(std::nearbyint(e/pdelta));
                            if(qs==0) return;
                            const double before=double(e)*e;
                            const double after=double(e-float(qs)*pdelta)*double(e-float(qs)*pdelta);
                            const double red=before-after;
                            if(!(red>0.0)) return;
                            // Local FEAR derivative: aud_cost is monotone in band
                            // error; salience only distributes that band value over
                            // coefficients and protects exposed tonal peaks.
                            // FEAR-consistent Precision utility (p=1).
                            // Precision must buy error reduction in the same perceptual
                            // geometry as the SFC/FBR path, not raw PCM-MSE geometry.
                            // w_b is normalized per-frame FEAR importance in (0,1].
                            const double fear_w=aud_w[b];
                            const double red_cost=fear_w*red*sal;
                            const double utility=red_cost-lambda*double(LX_PREC_RATE_MUL)*rcoord;
                            if(utility>0.0) cand.push_back({utility,red_cost,rcoord,e/pdelta,pdelta,i,b,axis});
                        };
                        push_axis(aerr,0);
                        if(nch==2) push_axis(berr,1);
                    }
                }

                if(cand.empty()) return;
                // D_N is invariant under coordinate permutation, so a full utility
                // sort is pure overhead.  Only select the best K_LONG entries when
                // the candidate set actually exceeds the lattice scratch capacity.
                if(cand.size()>size_t(K_LONG)){
                    std::nth_element(cand.begin(),cand.begin()+K_LONG,cand.end(),
                        [](const Cand&a,const Cand&b){return a.utility>b.utility;});
                    cand.resize(K_LONG);
                }

                // Joint D_N quantization in dimensionless coordinates.  Per-band
                // quantizer steps are absorbed into u=e/pdelta, so one D_N lattice
                // spans coefficients from multiple ERBs without breaking their
                // established FEAR scales.
                const int n=int(std::min(cand.size(),size_t(K_LONG)));
                alignas(64) std::array<float,K_LONG> u{};
                alignas(64) std::array<int32_t,K_LONG> qv{};
                for(int n0=0;n0<n;++n0) u[n0]=cand[size_t(n0)].u;
                dn_nearest_i32(u.data(),n,1.0f,qv.data());

                for(int n0=0;n0<n;++n0){
                    const auto& c=cand[size_t(n0)];
                    const int32_t q=qv[n0];
                    if(q==0) continue;
                    if(c.axis==0) qA[c.i]=q; else qB[c.i]=q;
                    ++prec_coords;
                }

                // Materialize in the exact decoder order.  Precision from a
                // lower formed band becomes context for continuation of the next
                // band, so regenerate the final SFC chain and apply each band's
                // correction immediately after forming it.
                tmpL=decL; tmpR=decR;
                for(int j=0;j<lx_sfc::SFC_BANDS;++j){
                    if(!(best_mask&(1u<<j))) continue;
                    const int b=lx_sfc::SFC_FIRST_BAND+j,lo=erb_dec.edge[b],hi=erb_dec.edge[b+1];
                    const float target_l2=lx_sfc::decode_gain32(sfc_gain[j])*std::sqrt(2.0f*float(fr.k));
                    if(fd.mode[j]){
                        const int sb=b-1; const int slo=erb_dec.edge[sb],shi=erb_dec.edge[sb+1];
                        lx_sfc::fold_stereo_band(tmpL.data(),tmpR.data(),slo,shi,lo,hi,target_l2);
                    }else lx_sfc::continue_stereo_band_guided(tmpL.data(),tmpR.data(),lo,hi,target_l2,uint32_t(fi),fd.ar_k1[j],fd.ar_k2[j]);
                    if(!fd.mode[j]){
                        lx_sfc::apply_spectral_tilt3(tmpL.data(),tmpR.data(),lo,hi,target_l2,fd.tilt[j]);
                        lx_sfc::apply_sfc_diffuse_guard(tmpL.data(),tmpR.data(),lo,hi,target_l2,fd.tilt[j],sfc_guard_exposure[j]);
                    }
                    if(fd.ifc_on[j]) lx_sfc::apply_ifc_band(tmpL.data(),tmpR.data(),lo,hi,target_l2,fd.ifc_mode[j],fd.ifc_pos[j],fd.ifc_amp[j]);
                    const int nch=(b>=int(is_start[fi]))?1:2;
                    const int sk=int(delta_scale[fi*ERB_BANDS+b]);
                    const float qdelta=delta_code_f[std::clamp(sk,0,480)];
#if LX_PREC_RES_MODE == 2 || LX_PREC_RES_MODE == 6
                    const float pdelta=0.5f*qdelta;
#elif LX_PREC_RES_MODE == 3
                    const float pdelta=0.25f*qdelta;
#elif LX_PREC_RES_MODE == 4
                    const float pdelta=2.0f*qdelta;
#else
                    const float pdelta=qdelta;
#endif
                    const auto axis=(nch==1)?intensity_axis_f(is_angle[fi][b]):IntensityAxisF{1.0f,0.0f}; const float ct=axis.cosine,st=axis.sine;
                    for(int i=lo;i<hi;++i) prec_bins+=uint64_t((qA[i]!=0)||(qB[i]!=0));
                    lx_sfc::guide_stereo_band_with_precision(tmpL.data(),tmpR.data(),lo,hi,target_l2,
                        qA.data()+lo,qB.data()+lo,nch,smode,ct,st,pdelta);
                }
            };
            switch(fr.block){case BlockSize::Long2048:precision_dn_frame(eL);break;case BlockSize::Medium1024:precision_dn_frame(e1024);break;case BlockSize::Short512:precision_dn_frame(eS);break;case BlockSize::Micro256:precision_dn_frame(e256);break;}
#endif

            // v0.51: no CPM line coding any more (one coded partial inside an SFC band; it was chosen in 1.6 % of the
            // frames at 128 kbit/s, in fewer above, and changed neither LXP nor Zimtohrli). The frame flag 0x80 of
            // the control byte stays 0; the decoder still reads the lines of files from older encoders.

            // gain-only anti-collapse.  The decoder can infer this state
            // exactly from the ordinary direct quantizer: a non-SFC high band
            // whose complete coded shape is ZERO consumes one 7-bit gain from
            // the separate AC tail.  No per-band mode flag is transmitted.
            {
                auto apply_ac=[&](const auto& erb_dec){
                    for(int j=0;j<lx_sfc::SFC_BANDS;++j){
                        if(fd.mask&(1u<<j)) continue;
                        const int b=lx_sfc::SFC_FIRST_BAND+j, lo=erb_dec.edge[b], hi=erb_dec.edge[b+1];
                        const int nch=(b>=int(is_start[fi]))?1:2;
                        uint32_t nz=0;
                        for(int ii=lo;ii<hi;++ii) nz |= uint32_t(qA[ii]!=0) | uint32_t((nch==2)&&(qB[ii]!=0));
                        if(nz) continue;
                        const double band_e=double(statEL[fi][b])+double(statER[fi][b]);
                        const double gain_rms=std::sqrt(band_e/(2.0*double(fr.k)));
                        // ungated anti-collapse.  A collapsed direct HF band carries
                        // its source-band RMS gain directly; masking no longer attenuates the
                        // anti-collapse amplitude.  Syntax remains unchanged and decoder-inferable.
                        const uint8_t gq=lx_sfc::quantize_gain32_ac(float(gain_rms));
                        sf_ac_on[fi-beg][j]=1; sf_ac_gain[fi-beg][j]=gq;
                        const float target_l2=lx_sfc::decode_gain32(gq)*std::sqrt(2.0f*float(fr.k));
                        const auto axis=(nch==1)?intensity_axis_f(is_angle[fi][b]):IntensityAxisF{1.0f,0.0f};
                        const float ct=axis.cosine,st=axis.sine;
                        lx_sfc::anti_collapse_stereo_band(tmpL.data(),tmpR.data(),lo,hi,target_l2,uint32_t(fi),nch==1,ct,st,smode);
                    }
                };
                switch(fr.block){case BlockSize::Long2048:apply_ac(eL);break;case BlockSize::Medium1024:apply_ac(e1024);break;case BlockSize::Short512:apply_ac(eS);break;case BlockSize::Micro256:apply_ac(e256);break;}
            }

            // Encoder-side gain bookkeeping exists solely for optional recon PCM.
            // The bitstream decoder derives the same gain from q, so normal encoding
            // skips this complete per-band q-vector scan.
            if(recon){
                auto& dgL=recon_direct_gain_l[fi]; auto& dgR=recon_direct_gain_r[fi];
                const auto& ed=edges_for(fr.block);
                for(int b=0;b<ERB_BANDS;++b){
                    if(b>=lx_sfc::SFC_FIRST_BAND){
                        const int j=b-lx_sfc::SFC_FIRST_BAND;
                        if((fd.mask&(1u<<j)) || sf_ac_on[fi-beg][j]) continue;
                    }
                    if(g_lattice_family==lx_lattice::TCQ){ dgL[b]=1.f; dgR[b]=1.f; continue; }
                    const int lo=ed[b],hi=ed[b+1];
                    const int nch=(b>=int(is_start[fi]))?1:2;
                    const int sk=int(delta_scale[fi*ERB_BANDS+b]);
                    const float delta=delta_code_f[std::clamp(sk,0,480)];
                    if(!smode && nch==2){
                        const float g=lr_gain[fi][b];
                        dgL[b]=lx_conditional_gain::conditional_dn_gain(qA.data()+lo,nullptr,hi-lo,1,b,delta*g);
                        dgR[b]=lx_conditional_gain::conditional_dn_gain(qB.data()+lo,nullptr,hi-lo,1,b,delta/g);
                    }else{
                        const float gg=lx_conditional_gain::conditional_dn_gain(qA.data()+lo,qB.data()+lo,hi-lo,nch,b,delta);
                        dgL[b]=gg;dgR[b]=gg;
                    }
                }
            }

            // Replace quantizer bookkeeping by the actual final reconstruction
            // error, including formed bands, so reported MSE/SNR are real.
            frame_error_energy=0.0; frame_source_energy=0.0;
            for(int i=0;i<fr.coded_bins;++i){
                const double dl=double(l[i])-tmpL[i],dr=double(r[i])-tmpR[i];
                frame_error_energy+=dl*dl+dr*dr;
                frame_source_energy+=double(l[i])*l[i]+double(r[i])*r[i];
            }

            // Decoder-synchronous spectral state must not depend on whether the
            // caller requested a PCM reconstruction file.  Subsequent temporal
            // tools (SFC/CPM/etc.) consume this reconstructed spectrum, so keep
            // the encoder state identical in CLI, GUI and benchmark modes.
            std::copy(tmpL.begin(),tmpL.begin()+fr.coded_bins,l);
            std::copy(tmpR.begin(),tmpR.begin()+fr.coded_bins,r);
            std::fill(l+fr.coded_bins,l+fr.k,0.f);
            std::fill(r+fr.coded_bins,r+fr.k,0.f);
#if defined(LX_OMP_PARALLEL)
            #pragma omp ordered
#endif
            {
            // v0.41: coset-constrained coordinate coding of the direct tiles.
            {
                const lx_bwtile::Cpm cpm{};   // off: the encoder codes no CPM line (v0.51)
                // v0.48 fix: clear the coordinates above the coded range. They kept the values of an earlier, longer block,
                // while the decoder has zeros there; the temporal context of the last coded bin reads one of them when the
                // top band is coded directly in a 768 / 512 / 384 block, and the streams ran apart (present since v0.44).
                std::fill(qA.begin()+int(fr.coded_bins),qA.begin()+int(fr.k),0); std::fill(qB.begin()+int(fr.coded_bins),qB.begin()+int(fr.k),0);
                { static FILE* qd=[](){const char*p=std::getenv("LX_DUMP_QE");return p?std::fopen(p,"wb"):nullptr;}();   // research: same layout as the decoder's LX_DUMP_Q
                  if(qd){ int32_t h[6]={int32_t(fr.k),bw_geom.cut,bw_geom.istart,int32_t(bw_geom.sfc_mask),int32_t(bw_geom.esc_mask),int32_t(cpm.on)}; std::fwrite(h,4,6,qd);
                    std::fwrite(bw_geom.edge,4,size_t(lx_bwtile::BANDS+1),qd); std::fwrite(qA.data(),4,size_t(fr.k),qd); std::fwrite(qB.data(),4,size_t(fr.k),qd); std::fflush(qd);} }
#ifdef LXVOXEL_RESEARCH_ENV
                { static FILE* fd=[](){const char*p=std::getenv("LX_DUMP_FR");return p?std::fopen(p,"w"):nullptr;}();   // research: step code and non-zero count per band
                  if(fd){ const auto& ed=edges_for(fr.block); std::fprintf(fd,"F %zu pos %zu k %d mode %d cut %d is %d |",fi,size_t(fr.sample_pos),int(fr.k),int(modes[fi]),int(bw_geom.cut),int(bw_geom.istart));
                    for(int b=0;b<ERB_BANDS;++b){ int nz=0; for(int i=ed[b];i<ed[b+1];++i){ nz+=(qA[size_t(i)]!=0)+(qB[size_t(i)]!=0); } std::fprintf(fd," %d:%d/%d",int(delta_scale[fi*ERB_BANDS+size_t(b)]),nz,2*(ed[b+1]-ed[b])); }
                    std::fprintf(fd,"\n"); } }
#endif
                if(!lx_bwtile::encode_frame(bw_enc,bw_model,bw_hist,bw_geom,qA,qB,cpm))
                    throw std::runtime_error("BW tile is not a lattice point");
                ++bw64_index_count;
            }
            /* obsolete coordinate tokenization replaced by BW64 indices */
            auto tokenize_bands=[&](const auto& erb_dec){
                for(int b=0;b<ERB_BANDS;++b){
                    const uint8_t fctx=uint8_t(b>>1);
                    const int lo=erb_dec.edge[b],hi=erb_dec.edge[b+1];
                    const int nch=(b>=int(is_start[fi]))?1:2;
                    for(int ch=0;ch<nch;++ch){
                        const int32_t* x=ch?qB.data():qA.data();
                        uint8_t ps=0;
                        if(magpred_prev_valid[ch][b] && magpred_prev_nz[ch][b]){
                            const uint64_t q1=magpred_prev_q1[ch][b];
                            const uint64_t nz=magpred_prev_nz[ch][b];
                            ps = uint8_t(1u + uint32_t(q1 >= 2u*nz) + uint32_t(q1 >= 4u*nz));
                        }
                        const uint8_t mbase=uint8_t(unsigned(MAG_CTX_MAP[b])*MAG_PRED_STATES + ps);
                        uint64_t cur_q1=0; uint32_t cur_nz=0;
                        uint8_t prev_count=0;
                        uint8_t prev_mag_state=0;
                        for(int i=lo;i<hi;){
                            // Native BW64 grammar: symbols 10 and 9 encode 64 or 8
                            // consecutive zero coordinates (band-local and vector-aligned).
                            // Source remains one 64-bin BW64 point per quantized channel.
                            const int zero_run=(hi-i>=64 && (i&63)==0)?64:((hi-i>=8 && (i&7)==0)?8:0);
                            if(zero_run){
                                bool all_zero=true;
                                for(int j=0;j<zero_run;++j)all_zero &= (x[i+j]==0);
                                if(all_zero){
                                    uint8_t ts=0;
                                    if(magpred_prev_valid[ch][b]){
                                        const uint32_t den=uint32_t(std::max(1,hi-lo));
                                        ts=uint8_t(1u+std::min(2u,(3u*magpred_prev_nz[ch][b])/den));
                                    }
                                    const uint16_t cctx=uint16_t((unsigned(fctx)*3u+prev_count)*CLASS_TEMP_STATES+ts);
                                    const uint8_t tup=uint8_t(zero_run==64?10:9);
                                    keyClass[nClass++]=uint16_t(unsigned(cctx)*11u+tup);
                                    ++hClass[cctx][tup];prev_count=0;i+=zero_run;continue;
                                }
                            }
                            const int32_t v0=x[i];
                            const uint32_t m0=uint32_t(v0<0?-int64_t(v0):int64_t(v0));
                            const uint8_t c0=uint8_t(v0==0?0:(v0>0?1:2));
                            uint32_t m1=0; uint8_t c1=0;
                            if(i+1<hi){
                                const int32_t v1=x[i+1];
                                m1=uint32_t(v1<0?-int64_t(v1):int64_t(v1));
                                c1=uint8_t(v1==0?0:(v1>0?1:2));
                            }
                            const uint8_t tup=uint8_t(c0+3u*c1);
                            uint8_t ts=0;
                            if(magpred_prev_valid[ch][b]){
                                const uint32_t den=uint32_t(std::max(1,hi-lo));
                                ts=uint8_t(1u+std::min(2u,(3u*magpred_prev_nz[ch][b])/den));
                            }
                            const uint16_t cctx=uint16_t((unsigned(fctx)*3u+prev_count)*CLASS_TEMP_STATES+ts);
                            keyClass[nClass++]=uint16_t(unsigned(cctx)*11u+tup);
                            ++hClass[cctx][tup];
                            auto emit_mag=[&](uint32_t mag){
                                if(!mag)return;
                                cur_q1 += mag; ++cur_nz;
                                const uint32_t u=mag-1u;
                                const uint8_t msym=uint8_t(std::min(u,uint32_t(MAG_ESC)));
                                const uint16_t mctx=uint16_t(unsigned(mbase)*MAG_LOCAL_STATES + prev_mag_state);
                                keyMag[nMag++]=uint16_t(unsigned(mctx)*MAG_ALPHA+msym);++hMag[mctx][msym];
                                prev_mag_state=uint8_t(1u + uint32_t(mag>1u));
                                const uint32_t esc=uint32_t(u>=uint32_t(MAG_ESC));
                                if(vox && esc) vox_beta::put_uleb128(vp.mag_raw,u);
                                raw_hi_bytes+=esc*(1u+uint32_t(u>=128u)+uint32_t(u>=16384u)+uint32_t(u>=2097152u)+uint32_t(u>=268435456u));
                            };
                            emit_mag(m0); if(i+1<hi)emit_mag(m1);
                            prev_count=uint8_t((c0!=0u)+(c1!=0u));
                            i+=2;
                        }
                        magpred_prev_q1[ch][b]=cur_q1;
                        magpred_prev_nz[ch][b]=cur_nz;
                        magpred_prev_valid[ch][b]=1u;
                    }
                    for(int ch=nch;ch<2;++ch){magpred_prev_q1[ch][b]=0;magpred_prev_nz[ch][b]=0;magpred_prev_valid[ch][b]=0;}
                }
            };
            // No per-ERB class/magnitude symbolization in v0.38.
            const size_t nib=size_t(ERB_BANDS-int(is_start[fi]));
            is_bands+=nib;is_frames+=size_t(nib!=0);
            // Syntax overhead relative to the existing LR/MS + block header:
            // one Intensity-enable flag per frame, then 2 bits for each active
            // high-band KLT angle.  With four bands this is exactly 9 bits/frame.
            is_side_bits+=is_frame_bits(nib?uint64_t((is_cfg==4?2:0)+(is_cfg==4?is_bits_cfg():is_code_count_cfg()*is_bits_cfg())):0u);
            mse+=frame_error_energy;
            en+=frame_source_energy;
            msc+=smode;
            n1024+=fr.block==BlockSize::Medium1024;
            n512 +=fr.block==BlockSize::Short512;
            n256 +=fr.block==BlockSize::Micro256;
            } // ordered tokenization / deterministic stream assembly
        }

        bw64_index_payload=bw_enc.finish();
        std::vector<uint8_t> sfc_side_syms; unsigned sfc_side_k=0; size_t side_bytes_sf=0;
        if(vox && !side_ac){
            // R338 hybrid: Gain + AR1 use bounded adaptive Rice residual coding.
            // AR2 + Tilt share a geometric rANS prefix with the existing scale stream.
            std::array<std::vector<std::pair<int,int>>,3> rice_residuals; // SFC gain, AC gain, AR1
            sfc_side_syms.clear(); sfc_side_syms.reserve(512);
            lx_gainpred::State sgp, a1p, a2p, tp, acp;
            auto emit_side=[&](int q,int pr){if(pr>=0)sfc_side_syms.push_back(lx_sideinfo_rans::symbol(q,pr));};
            for(size_t fi=beg;fi<end;++fi){
                const int lf=int(fi-beg);sgp.begin_frame(lf);a1p.begin_frame(lf);a2p.begin_frame(lf);tp.begin_frame(lf);
                const auto& gd=sf_sfc[fi-beg];
                for(int j=0;j<lx_sfc::SFC_BANDS;++j) if(gd.mask&(1u<<j)){
                    int q=int(gd.gain[j]),pr=sgp.predict(j);rice_residuals[0].emplace_back(q,pr);sgp.observe(j,q);
                    if(!gd.mode[j]){
                        q=int(gd.ar_k1[j]);pr=a1p.predict(j);rice_residuals[2].emplace_back(q,pr);a1p.observe(j,q);
                        q=int(gd.ar_k2[j]);pr=a2p.predict(j);emit_side(q,pr);a2p.observe(j,q);
                        q=int(gd.tilt[j]);pr=tp.predict(j);emit_side(q,pr);tp.observe(j,q);
                    }
                }
            }
            for(size_t fi=beg;fi<end;++fi){
                const int lf=int(fi-beg);acp.begin_frame(lf);
                for(int j=0;j<lx_sfc::SFC_BANDS;++j) if(sf_ac_on[fi-beg][j]){
                    const int q=int(sf_ac_gain[fi-beg][j]),pr=acp.predict(j);rice_residuals[1].emplace_back(q,pr);acp.observe(j,q);
                }
            }
            auto best_rice_parameter=[](const auto& pairs)->unsigned{
                unsigned best=0;uint64_t best_bits=~uint64_t(0);
                for(unsigned k=0;k<=lx_gainpred::MAX_RICE_K;++k){
                    uint64_t bits=0;for(const auto& qp:pairs)bits+=lx_gainpred::bit_cost(qp.first,qp.second,k);
                    if(bits<best_bits){best_bits=bits;best=k;}
                }
                return best;
            };
            const unsigned gain_k=best_rice_parameter(rice_residuals[0]);
            const unsigned ac_gain_k=best_rice_parameter(rice_residuals[1]);
            const unsigned ar1_k=best_rice_parameter(rice_residuals[2]);

            // R348: SGC uses 3-bit angle indices but entropy-codes the exact
            // index residual against a deterministic temporal/spatial predictor.
            // A two-bit Rice parameter is selected once per superframe.
            constexpr int SGC_NG=lx_sfc::SFC_FIRST_BAND/2;
            struct SgcPredState {
                std::array<int,SGC_NG> last{}, prior{}, current{};
                SgcPredState(){last.fill(-1);prior.fill(-1);current.fill(-1);}
                void begin_frame(){prior=last;current.fill(-1);}
                int predict(int g) const {
                    const int t=prior[g];
                    const int a=g?current[g-1]:-1;
                    const int c=g?prior[g-1]:-1;
                    if(t>=0 && a>=0 && c>=0){const int z=t+a-c;return std::clamp(z,std::min(t,a),std::max(t,a));}
                    if(t>=0)return t;if(a>=0)return a;return -1;
                }
                void observe(int g,int q){current[g]=q;last[g]=q;}
            };
            auto sgc_zz=[](int v)->unsigned{return v>=0?unsigned(2*v):unsigned(-2*v-1);};
            auto sgc_cost=[&](int q,int pr,unsigned k)->unsigned{
                if(pr<0)return 3u;
                const unsigned quot=sgc_zz(q-pr)>>k;
                return quot<3u ? quot+1u+k : 6u;
            };
            unsigned sgc_k=0; uint64_t sgc_best_bits=~uint64_t(0);
            for(unsigned k=0;k<=2;++k){
                uint64_t bits=0;SgcPredState st;
                for(size_t fi=beg;fi<end;++fi){st.begin_frame();for(int g=0;g<SGC_NG;++g)if(sf_sgc_on[fi-beg][g]){const int q=int(sf_sgc_q[fi-beg][g]);const int pr=st.predict(g);bits+=sgc_cost(q,pr,k);st.observe(g,q);}}
                if(bits<sgc_best_bits){sgc_best_bits=bits;sgc_k=k;}
            }
            if(!sfc_side_syms.empty()){
                size_t best_bytes=~size_t(0);lx_rans4_fast::Scratch tmp;
                for(unsigned k=0;k<=7;++k){auto m=lx_sideinfo_rans::model(k);const auto e=lx_rans4_fast::encode4(sfc_side_syms.data(),sfc_side_syms.size(),m,tmp);if(e.bytes<best_bytes){best_bytes=e.bytes;sfc_side_k=k;}}
            }

            lx_gainpred::State sfc_writer_state,ar1_writer_state,ar2_writer_state,tilt_writer_state,ac_writer_state;
            SgcPredState sgc_writer_state;
            std::vector<uint8_t> sfc_main,ac_tail;vox_beta::SfcBitWriter sfcw(sfc_main);vox_beta::SfcBitWriter acw(ac_tail);
            sfcw.put(gain_k,3);sfcw.put(ar1_k,3);sfcw.put(sgc_k,2);sgc_side_bits+=2;if(!rice_residuals[1].empty())acw.put(ac_gain_k,3);
            auto put_sgc_rice=[&](int q,int pr)->unsigned{
                if(pr<0){sfcw.put(unsigned(q),3);return 3u;}
                const unsigned z=sgc_zz(q-pr),quot=z>>sgc_k;
                if(quot>=3u){sfcw.put(7u,3);sfcw.put(unsigned(q),3);return 6u;}
                if(quot)sfcw.put((1u<<quot)-1u,quot);sfcw.put(0u,1);if(sgc_k)sfcw.put(z&((1u<<sgc_k)-1u),sgc_k);return 1u+quot+sgc_k;
            };
            const uint64_t sgc_bits_before=sgc_side_bits-2u;
            for(size_t fi=beg;fi<end;++fi){
                sfc_writer_state.begin_frame(int(fi-beg));ar1_writer_state.begin_frame(int(fi-beg));ar2_writer_state.begin_frame(int(fi-beg));tilt_writer_state.begin_frame(int(fi-beg));ac_writer_state.begin_frame(int(fi-beg));sgc_writer_state.begin_frame();
                if(modes[fi]){
                    constexpr int NG=lx_sfc::SFC_FIRST_BAND/2;uint64_t mask=0;int ksgc=0;
                    for(int g=0;g<NG;++g)if(sf_sgc_on[fi-beg][g]){mask|=uint64_t(1)<<g;++ksgc;}
                    sfcw.put(ksgc?1u:0u,1);sgc_side_bits+=1;
                    if(ksgc){for(int j=0;j<ksgc;++j)sfcw.put(1u,1);sfcw.put(0u,1);sgc_side_bits+=uint64_t(ksgc+1);const unsigned rb=sgc_rank_bits(NG,ksgc);if(rb){sfcw.put(sgc_rank_mask_n(mask,NG,ksgc),rb);sgc_side_bits+=rb;}for(int g=0;g<NG;++g)if(mask&(uint64_t(1)<<g)){const int q=int(sf_sgc_q[fi-beg][g]),pr=sgc_writer_state.predict(g);sgc_side_bits+=put_sgc_rice(q,pr);sgc_writer_state.observe(g,q);}}
                }
                const auto& fd=sf_sfc[fi-beg];const int istart=int(is_start[fi]);const bool is_enabled=istart<ERB_BANDS;
                if(is_cfg!=4&&istart!=ERB_BANDS&&istart!=IS_FIRST_BAND)throw std::runtime_error("non-suffix IS syntax mismatch");
                const bool frame_ifc_any=std::any_of(fd.ifc_on.begin(),fd.ifc_on.end(),[](uint8_t v){return v!=0;});const BlockSize bs=plan[fi].block;
                const uint8_t ctrl=uint8_t(block_low_bit(bs)|(modes[fi]?2u:0u)|(is_enabled?4u:0u)|(uint8_t(std::popcount(unsigned(fd.mask))&7u)<<3)|(frame_ifc_any?0x40u:0u));   // bit 0x80 (CPM line follows) is never set since v0.51
                const size_t lf=fi-beg;vp.block_hi[lf>>3]|=uint8_t(block_high_bit(bs)<<(lf&7u));
                if(vox->var_overlap() && plan[fi].ohr>OVL/2) vp.block_hi[(((end-beg)+7u)>>3)+(lf>>3)]|=uint8_t(1u<<(lf&7u));const uint32_t ang=pack_is_angle_byte(is_angle[fi]);vp.side.push_back(ctrl);
                if(is_enabled){if(is_cfg==4){const unsigned nib=unsigned(ERB_BANDS-istart);sfcw.put(nib-1u,2);sfcw.put(is_angle[fi][istart],unsigned(is_bits_cfg()));old_is_bits+=2u+unsigned(is_bits_cfg());}else{const unsigned ib=unsigned(is_code_count_cfg()*is_bits_cfg());sfcw.put(ang,ib);old_is_bits+=ib;}}
                const int k=std::popcount(unsigned(fd.mask));unsigned sfc_gain_bits_frame=0;
                if(k){sfcw.put(sfc_rank_mask(fd.mask),unsigned(lx_sfc::sfc_subset_bits(k)));for(int j=0;j<lx_sfc::SFC_BANDS;++j)if(fd.mask&(1u<<j)){
                    sfc_gain_bits_frame+=lx_gainpred::put(sfcw,fd.gain[j],sfc_writer_state.predict(j),gain_k);sfc_writer_state.observe(j,fd.gain[j]);sfcw.put(fd.mode[j],1);
                    if(!fd.mode[j]){
                        sfc_gain_bits_frame+=lx_gainpred::put(sfcw,fd.ar_k1[j],ar1_writer_state.predict(j),ar1_k);ar1_writer_state.observe(j,fd.ar_k1[j]);
                        int pr=ar2_writer_state.predict(j);sfc_gain_bits_frame+=lx_sideinfo_rans::put_raw_if_needed(sfcw,fd.ar_k2[j],pr,lx_sfc::SFC_AR_BITS);ar2_writer_state.observe(j,fd.ar_k2[j]);
                        pr=tilt_writer_state.predict(j);sfc_gain_bits_frame+=lx_sideinfo_rans::put_raw_if_needed(sfcw,fd.tilt[j],pr,lx_sfc::SFC_TILT_BITS);tilt_writer_state.observe(j,fd.tilt[j]);
                    }
                    if(frame_ifc_any)sfcw.put(fd.ifc_on[j],1);if(frame_ifc_any&&fd.ifc_on[j]){sfcw.put(fd.ifc_mode[j],lx_sfc::SFC_IFC_FILTER_BITS);sfcw.put(fd.ifc_pos[j],lx_sfc::SFC_IFC_POS_BITS);sfcw.put(fd.ifc_amp[j],lx_sfc::SFC_IFC_AMP_BITS);}
                }}
                unsigned ac_bits_frame=0;for(int j=0;j<lx_sfc::SFC_BANDS;++j)if(sf_ac_on[fi-beg][j]){ac_bits_frame+=lx_gainpred::put(acw,sf_ac_gain[fi-beg][j],ac_writer_state.predict(j),ac_gain_k);ac_writer_state.observe(j,sf_ac_gain[fi-beg][j]);}
                sfc_bits+=fd.nbits-unsigned(k)*lx_sfc::SFC_GAIN_BITS+sfc_gain_bits_frame+(frame_ifc_any?uint16_t(k):uint16_t(0))+ac_bits_frame;sfc_frames+=size_t(fd.nbits!=0);
            }
            sfc_bits+=6u+(rice_residuals[1].empty()?0u:3u);
            old_sgc_bits+=sgc_side_bits-sgc_bits_before; old_ac_bits+=(rice_residuals[1].empty()?0u:3u); old_side_syms+=sfc_side_syms.size(); side_stats.frames+=end-beg;
            for(const auto& qp:rice_residuals[1]) old_ac_bits+=lx_gainpred::bit_cost(qp.first,qp.second,ac_gain_k);
            sfcw.finish();acw.finish();if(sfc_main.size()>65535u||ac_tail.size()>65535u||sfc_side_syms.size()>65535u)throw std::runtime_error("SFC hybrid payload too large");
            vp.sfc.clear();vp.sfc.reserve(7+sfc_main.size()+ac_tail.size());auto p16=[&](uint16_t v){vp.sfc.push_back(uint8_t(v));vp.sfc.push_back(uint8_t(v>>8));};
            p16(uint16_t(sfc_main.size()));p16(uint16_t(ac_tail.size()));vp.sfc.push_back(uint8_t(sfc_side_k));p16(uint16_t(sfc_side_syms.size()));vp.sfc.insert(vp.sfc.end(),sfc_main.begin(),sfc_main.end());vp.sfc.insert(vp.sfc.end(),ac_tail.begin(),ac_tail.end());
            sfc_bits+=7u*8u;if(vp.sfc.size()>65535u)throw std::runtime_error("SFC payload too large");vp.h.reserved=uint16_t(vp.sfc.size());old_sfc_bytes+=vp.sfc.size();
        }

        const auto e0=profile_entropy?Clock::now():Clock::time_point{};
        const auto side_model=lx_sideinfo_rans::model(sfc_side_k);
        const auto esl=lx_sideinfo_rans::encode_prefix_then_main<256>(sfc_side_syms.data(),sfc_side_syms.size(),side_model,symScaleLo.get(),nScale,scale_lo_model,rsScaleLo);
        const auto elr=lx_rans4_fast::encode4(symLrScale.get(),nLrScale,lr_scale_model,rsLrScale);
        const size_t esl_bytes=side_steps?0u:esl.bytes, elr_bytes=side_steps?0u:elr.bytes;   // v0.54, flag 0x0400: both streams are empty
        old_scale_bytes+=esl_bytes; old_lr_bytes+=elr_bytes;
        if(side_ac){
            // v0.54: one range-coded side stream per superframe. It starts with the sizes of the other streams, then
            // the frames, then the anti-collapse gains in the order in which the decoder meets them.
            lx_side::Enc sc(side_stats_on?&side_stats:nullptr);
            uint32_t sizes[5]={uint32_t(esl_bytes),uint32_t(elr_bytes),uint32_t(vp.scale_raw.size()),uint32_t(vp.lr_raw.size()),uint32_t(vp.mag_raw.size())};
            lx_side::code_sizes(sc,side_state,sizes,!side_steps);
            lx_side::Cfg scfg; scfg.var_ovl=vox->var_overlap(); scfg.is_suffix=(is_cfg==4); scfg.ang_codes=is_code_count_cfg(); scfg.ang_bits=is_bits_cfg();
            scfg.gain_bits=int(lx_gainpred::GAIN_CODE_BITS); scfg.ar_bits=lx_sfc::SFC_AR_BITS; scfg.tilt_bits=lx_sfc::SFC_TILT_BITS;
            scfg.ifc_mode_bits=lx_sfc::SFC_IFC_FILTER_BITS; scfg.ifc_pos_bits=lx_sfc::SFC_IFC_POS_BITS; scfg.ifc_amp_bits=lx_sfc::SFC_IFC_AMP_BITS;
            for(size_t fi=beg;fi<end;++fi){
                const size_t lf=fi-beg; const auto& fd=sf_sfc[lf]; const int istart=int(is_start[fi]); const bool is_enabled=istart<ERB_BANDS;
                if(is_cfg!=4&&istart!=ERB_BANDS&&istart!=IS_FIRST_BAND)throw std::runtime_error("non-suffix IS syntax mismatch");
                const BlockSize bs=plan[fi].block;
                lx_side::Frame sfr;
                sfr.bs=uint8_t(block_low_bit(bs)|(block_high_bit(bs)<<1)); sfr.ovl=uint8_t(vox->var_overlap() && plan[fi].ohr>OVL/2);
                sfr.ms=uint8_t(modes[fi]?1:0); sfr.is_on=uint8_t(is_enabled); sfr.mask=fd.mask;
                sfr.ifc_any=uint8_t(std::any_of(fd.ifc_on.begin(),fd.ifc_on.end(),[](uint8_t v){return v!=0;}));
                if(sfr.ms) for(int g=0;g<lx_side::NG;++g) if(sf_sgc_on[lf][g]){ sfr.sgc_any=1; sfr.sgc_on[size_t(g)]=1; sfr.sgc_q[size_t(g)]=sf_sgc_q[lf][g]; }
                if(is_enabled){
                    if(is_cfg==4){ sfr.is_nib=uint8_t(ERB_BANDS-istart-1); sfr.ang[0]=is_angle[fi][istart]; }
                    else{ const uint32_t ang=pack_is_angle_byte(is_angle[fi]); const int ab=is_bits_cfg();
                        for(int g=0;g<is_code_count_cfg() && g<lx_side::NB && ab*g<32;++g) sfr.ang[size_t(g)]=uint8_t((ang>>(ab*g))&((uint32_t(1)<<ab)-1u)); }
                }
                for(int j=0;j<lx_sfc::SFC_BANDS;++j) if(fd.mask&(1u<<j)){
                    sfr.gain[size_t(j)]=fd.gain[j]; sfr.mode[size_t(j)]=fd.mode[j]; sfr.ar1[size_t(j)]=fd.ar_k1[j]; sfr.ar2[size_t(j)]=fd.ar_k2[j]; sfr.tilt[size_t(j)]=fd.tilt[j];
                    sfr.ifc_on[size_t(j)]=fd.ifc_on[j]; sfr.ifc_mode[size_t(j)]=fd.ifc_mode[j]; sfr.ifc_pos[size_t(j)]=fd.ifc_pos[j]; sfr.ifc_amp[size_t(j)]=fd.ifc_amp[j];
                }
                lx_side::code_frame(sc,side_state,sfr,scfg);
                sfc_frames+=size_t(fd.nbits!=0);
            }
            if(side_steps){
                static_assert(ERB_BANDS==lx_side::NSTEP);
                for(size_t i=0;i<nScale;++i) (void)lx_side::code_step(sc,side_state,int(i%size_t(ERB_BANDS)),int(symScaleLo[i]));
                for(size_t i=0;i<nLrScale;++i) (void)lx_side::code_lr(sc,side_state,int(symLrGroup[i]),int(symLrScale[i]));
            }
            for(size_t fi=beg;fi<end;++fi) for(int j=0;j<lx_sfc::SFC_BANDS;++j) if(sf_ac_on[fi-beg][j]) (void)lx_side::code_ac(sc,side_state,int(fi),j,int(sf_ac_gain[fi-beg][j]));
            vp.side=sc.finish(); vp.block_hi.clear(); vp.sfc.clear(); vp.h.reserved=0; side_bytes_sf=vp.side.size();
            sfc_bits+=8u*uint64_t(vp.side.size()); side_stats.frames+=end-beg;
        }
        size_t class_bytes=0,mag_bytes=0;
        uint64_t coded_symbols=side_steps?0u:esl.symbols+elr.symbols;
        if(vox){
            // Production VOX path: encode the canonical four-state stream once.
            // The previous path first produced an ISA-local 16-state stream and
            // then encoded the same symbols a second time for VOX serialization.
            // Four-state SIMD preserves the canonical lane assignment exactly.
            class_bytes=0; mag_bytes=bw64_index_payload.size(); coded_symbols+=bw64_index_count;
            vp.h.scale_symbols=uint32_t(nScale); vp.h.lr_symbols=uint32_t(nLrScale); vp.h.class_symbols=0; vp.h.mag_symbols=bw64_index_count;
            vp.scale_rans.assign(esl.data,esl.data+esl_bytes); vp.lr_rans.assign(elr.data,elr.data+elr_bytes);
            vp.class_rans.clear(); vp.mag_rans=std::move(bw64_index_payload);
            vp.h.scale_rans_bytes=uint32_t(vp.scale_rans.size()); vp.h.lr_rans_bytes=uint32_t(vp.lr_rans.size()); vp.h.class_rans_bytes=uint32_t(vp.class_rans.size()); vp.h.mag_rans_bytes=uint32_t(vp.mag_rans.size());
            vp.h.scale_raw_bytes=uint32_t(vp.scale_raw.size()); vp.h.lr_raw_bytes=uint32_t(vp.lr_raw.size()); vp.h.mag_raw_bytes=uint32_t(vp.mag_raw.size());
            const uint64_t res_packet_bytes_current=uint64_t(sizeof(vox_beta::SuperframeHeader))
                +uint64_t(vp.side.size())+uint64_t(vp.block_hi.size())+uint64_t(vp.sfc.size())
                +uint64_t(vp.scale_rans.size())+uint64_t(vp.lr_rans.size())+uint64_t(vp.class_rans.size())+uint64_t(vp.mag_rans.size())
                +uint64_t(vp.scale_raw.size())+uint64_t(vp.lr_raw.size())+uint64_t(vp.mag_raw.size());
            if(pilot_stats){
                const uint64_t entropy_bytes=uint64_t(vp.scale_rans.size())+uint64_t(vp.lr_rans.size())+uint64_t(vp.class_rans.size())+uint64_t(vp.mag_rans.size())
                    +uint64_t(vp.scale_raw.size())+uint64_t(vp.lr_raw.size())+uint64_t(vp.mag_raw.size());
                pilot_stats->packet_bits.push_back(8.0*double(res_packet_bytes_current));
                pilot_stats->entropy_bits.push_back(8.0*double(entropy_bytes));
                pilot_stats->overhead_bits.push_back(8.0*double(res_packet_bytes_current-entropy_bytes));
            }
            res_actual_packet_bits_cum+=8.0*double(res_packet_bytes_current);
            if(sf<fbr_pred_sf_bits.size()){
                // Calibrate rho against the entropy forecast *after* the
                // controller's own first-order quantizer displacement.  Using
                // the unshifted forecast here makes a good startup correction
                // look like a model error in the next superframe.
                const double Heff=std::max(1.0, fbr_pred_sf_bits[sf]
                    - fbr_pred_sf_slope[sf]*fbr_shift_applied);
                res_pred_cum+=Heff;
            }
            fbr_target_bits_cum+=fbr_target_cur_assigned;
            vox->add(std::move(vp));
        }else{
            class_bytes=0;mag_bytes=bw64_index_payload.size();coded_symbols+=bw64_index_count;
        }
        if(profile_entropy){
            const auto e1=Clock::now();
            entropy_ns+=std::chrono::duration<double,std::nano>(e1-e0).count();
        }
        entropy_symbols+=coded_symbols;

        if(side_ac) bytes+=class_bytes+mag_bytes+esl_bytes+elr_bytes+raw_hi_bytes+raw_scale_bytes+raw_lr_scale_bytes+4+side_bytes_sf;   // header + side stream
        else
        bytes+=class_bytes+mag_bytes+esl.bytes+elr.bytes+raw_hi_bytes+raw_scale_bytes+raw_lr_scale_bytes+12+vp.sfc.size();

        // Causal model adaptation. R206 adds a decoder-synchronous slow
        // probability memory across superframes. This attacks model reset /
        // sparse-child variance without adding contexts or side information.
        auto hClassEff=hClass;
        auto hMagEff=hMag;
        if(class_mem_num>0){
            for(int c=0;c<CLASS_TUPLE_CTX;++c)for(int a=0;a<11;++a){
                class_hist_mem[c][a]=(class_hist_mem[c][a]*uint64_t(class_mem_num)+4u)>>3;
                class_hist_mem[c][a]+=hClass[c][a];
                hClassEff[c][a]=uint32_t(std::min<uint64_t>(class_hist_mem[c][a],0xffffffffu));
            }
        }
        if(mag_mem_num>0){
            for(int c=0;c<MAG_CTX;++c)for(int a=0;a<MAG_ALPHA;++a){
                mag_hist_mem[c][a]=(mag_hist_mem[c][a]*uint64_t(mag_mem_num)+4u)>>3;
                mag_hist_mem[c][a]+=hMag[c][a];
                hMagEff[c][a]=uint32_t(std::min<uint64_t>(mag_hist_mem[c][a],0xffffffffu));
            }
        }
        // Sign-symmetric class regularization: significance is strongly
        // structured; coefficient sign is near-bypass. Pool sign-equivalent
        // tuple counts without changing the 9-symbol bitstream grammar.
        for(int c=0;c<CLASS_TUPLE_CTX;++c){
            auto &h=hClassEff[c];
            const uint32_t s10=h[1]+h[2]; const uint32_t a10=(s10+1u)>>1; h[1]=a10; h[2]=s10-a10;
            const uint32_t s01=h[3]+h[6]; const uint32_t a01=(s01+1u)>>1; h[3]=a01; h[6]=s01-a01;
            const uint32_t s11=h[4]+h[5]+h[7]+h[8]; const uint32_t q=s11>>2, r=s11&3u;
            h[4]=q+uint32_t(r>0); h[5]=q+uint32_t(r>1); h[7]=q+uint32_t(r>2); h[8]=q;
        }
        // Empirical-Bayes backoff for temporal child contexts.
        if(class_backoff>0 || mag_backoff>0){
            auto hc=hClassEff;
            for(int parent=0; parent<CLASS_FREQ_CTX*3; ++parent){
                std::array<uint32_t,11> pooled{};
                for(int t=0;t<CLASS_TEMP_STATES;++t)for(int a=0;a<11;++a)pooled[a]+=hClassEff[parent*CLASS_TEMP_STATES+t][a];
                for(int t=0;t<CLASS_TEMP_STATES;++t){
                    const int c=parent*CLASS_TEMP_STATES+t;
                    for(int a=0;a<11;++a)hc[c][a]=uint32_t(uint64_t(class_backoff)*hClassEff[c][a]+pooled[a]);
                }
            }
            auto hm=hMagEff;
            for(int parent=0; parent<MAG_BASE_CTX; ++parent){
                std::array<uint32_t,MAG_ALPHA> pooled{};
                constexpr int NST=MAG_PRED_STATES*MAG_LOCAL_STATES;
                for(int t=0;t<NST;++t)for(int a=0;a<MAG_ALPHA;++a)pooled[a]+=hMagEff[parent*NST+t][a];
                for(int t=0;t<NST;++t){
                    const int c=parent*NST+t;
                    for(int a=0;a<MAG_ALPHA;++a)hm[c][a]=uint32_t(uint64_t(mag_backoff)*hMagEff[c][a]+pooled[a]);
                }
            }
            class_model.rebuild_encoder_only(class_backoff>0?hc:hClassEff);
            mag_model.rebuild_encoder_only(mag_backoff>0?hm:hMagEff);
        }else{
            class_model.rebuild_encoder_only(hClassEff);
            mag_model.rebuild_encoder_only(hMagEff);
        }
        {
            std::array<uint32_t,256> hs=hScaleLo;
            constexpr uint32_t SCALE_MEM_NUM=5;
            for(int a=0;a<256;++a){
                scale_hist_mem[a]=(scale_hist_mem[a]*SCALE_MEM_NUM+4u)>>3;
                scale_hist_mem[a]+=hScaleLo[a];
                hs[a]=uint32_t(std::min<uint64_t>(scale_hist_mem[a],0xffffffffu));
            }
            scale_lo_model.build_encoder_only(hs);
        }
        {
            std::array<uint32_t,256> hs=hLrScale;
            constexpr uint32_t LR_SCALE_MEM_NUM=5;
            for(int a=0;a<256;++a){
                lr_scale_hist_mem[a]=(lr_scale_hist_mem[a]*LR_SCALE_MEM_NUM+4u)>>3;
                lr_scale_hist_mem[a]+=hLrScale[a];
                hs[a]=uint32_t(std::min<uint64_t>(lr_scale_hist_mem[a],0xffffffffu));
            }
            lr_scale_model.build_encoder_only(hs);
        }
    }
    if(!side_ac){   // with adaptive side information both are part of the side stream counted above
    bytes+=(4*plan.size()+7)/8;
    bytes+=(is_side_bits+7)/8;
    }
    if(vox && !side_ac && side_stats_on && side_stats.frames){
        const double fr=double(side_stats.frames);
        std::fprintf(stderr,"side_stats_old frames %llu | control 8.00 + block planes %.2f bit/frame (raw) | sgc %.2f | is %.2f | ac %.2f | rest of the sfc payload (sfc fields, envelope, padding) %.2f | sfc payload %.2f bit/frame | plus %.2f AR2/tilt symbols/frame in the scale stream | scale rANS %.2f bit/frame | lr rANS %.2f bit/frame\n",
            (unsigned long long)side_stats.frames,vox->var_overlap()?2.0:1.0,double(old_sgc_bits)/fr,double(old_is_bits)/fr,double(old_ac_bits)/fr,
            (8.0*double(old_sfc_bytes)-double(old_sgc_bits+old_is_bits+old_ac_bits))/fr,8.0*double(old_sfc_bytes)/fr,double(old_side_syms)/fr,8.0*double(old_scale_bytes)/fr,8.0*double(old_lr_bytes)/fr);
    }
    if(side_ac && side_stats_on && side_stats.frames){
        static const char* const nm[lx_side::CAT_N]={"sizes","control","sgc","is","sfc","ac","steps","lr"};
        const double fr=double(side_stats.frames); double tot=0.0;
        std::fprintf(stderr,"side_stats frames %llu bytes %llu (%.2f bit/frame)",(unsigned long long)side_stats.frames,(unsigned long long)side_stats.bytes,8.0*double(side_stats.bytes)/fr);
        for(int i=0;i<lx_side::CAT_N;++i){ std::fprintf(stderr," | %s %.2f bit/frame, %.2f symbols/frame",nm[i],side_stats.bits[size_t(i)]/fr,double(side_stats.syms[size_t(i)])/fr); tot+=side_stats.bits[size_t(i)]; }
        std::fprintf(stderr," | sum %.2f bit/frame | scale rANS %.2f bit/frame | lr rANS %.2f bit/frame\n",tot/fr,8.0*double(old_scale_bytes)/fr,8.0*double(old_lr_bytes)/fr);
    }
    if(psq_enabled_hot) bytes+=(uint64_t(ERB_BANDS)*uint64_t(plan.size())+7u)/8u; // one PSQ basis bit/ERB
    // Scale indices are already carried by the predictive rANS scale streams.
    if(recon){
        // v0.28: decoder-synchronous Conditional-D_n correction on all Direct-LVQ bands.
        for(size_t fi=0;fi<plan.size();++fi){
            const auto& fr=plan[fi];
            const auto& edge=edges_for(fr.block);
            const size_t off=fr.coeff_off;
            for(int b=0;b<ERB_BANDS;++b){
                const int lo=edge[b],hi=edge[b+1];
                const float gL=recon_direct_gain_l[fi][b],gR=recon_direct_gain_r[fi][b];
                for(int i=lo;i<hi;++i){cL[off+size_t(i)]*=gL;cR[off+size_t(i)]*=gR;}
            }
        }
        std::vector<lx_nsmdct::Frame> fs;fs.reserve(plan.size());
        for(const auto&fr:plan){lx_nsmdct::Frame f;f.pos=fr.sample_pos;f.n=fr.k;f.off=fr.coeff_off;f.ohl=fr.ohl;f.ohr=fr.ohr;fs.push_back(f);}
        VariableLowOverlapMDCT invL,invR;std::vector<float>L,R;
#if defined(LXVOXEL_SINGLE_THREAD)
        invL.synthesis(cL.data(),ns,fs,L);
        invR.synthesis(cR.data(),ns,fs,R);
#else
        std::thread tr([&]{invR.synthesis(cR.data(),ns,fs,R);});
        invL.synthesis(cL.data(),ns,fs,L);
        tr.join();
#endif
        recon->resize(2*ns);
        for(size_t i=0;i<ns;++i){(*recon)[2*i]=L[i];(*recon)[2*i+1]=R[i];}
    }
    LXT_MARK(3);
    return {bytes,mse,en,plan.size(),n1024,n512,n256,msc,is_frames,is_bands,is_side_bits,sfc_bits,sfc_frames,prec_bins,prec_coords,entropy_ns,entropy_symbols,bpc,tns_side_bits,tns_frames,rate_saturated,fbr_physical_kbps,fbr_debug_kkt_mu,fbr_debug_kkt_C};
}
