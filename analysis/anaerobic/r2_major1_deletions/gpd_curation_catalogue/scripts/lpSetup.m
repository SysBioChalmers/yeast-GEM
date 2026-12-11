function P = lpSetup(model)
% Gurobi problem for max growth.
P.A = sparse(model.S); P.rhs = full(model.b(:,1)); P.sense = repmat('=', size(model.S,1), 1);
P.obj = full(model.c); P.modelsense = 'max'; P.lb = model.lb; P.ub = model.ub;
P.vtype = repmat('C', numel(model.rxns), 1);
end
