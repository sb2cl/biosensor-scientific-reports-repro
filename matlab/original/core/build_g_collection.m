function g_all = build_g_collection(evol_list, m_list, t1, t2)
% BUILD_G_COLLECTION
% Build one g structure per experiment.

nExp = numel(evol_list);
g_all = cell(nExp,1);

for e = 1:nExp
    g_all{e} = build_g_from_evol(evol_list{e}, m_list(e), t1, t2);
end
end