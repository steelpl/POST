function d = distdim(d, from, to)
if strcmp(from, 'km') && strcmp(to, 'ft'); d = d * (1000 / 0.3048); else; error('unsupported'); end
end
