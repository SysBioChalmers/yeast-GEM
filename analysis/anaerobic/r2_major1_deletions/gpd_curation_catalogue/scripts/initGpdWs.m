function ws = initGpdWs()
ws = getenv('GPD_WS');  % workspace with ygem912/, raven_b3/ and gpd/ (see HANDOVER.md)
if isempty(ws), error('Set the GPD_WS environment variable, see HANDOVER.md'); end
end
