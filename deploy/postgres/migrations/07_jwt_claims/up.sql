-- PostgREST >= 10 only provides the jwt claims as json (request.jwt.claims), the policies & functions
--  of 05_accounts use the per-claim settings older versions provided (request.jwt.claim.<claim>),
--  so we set those from the json before each request (PGRST_DB_PRE_REQUEST=postgrest.pre_request)
create schema if not exists "postgrest";
grant usage on schema "postgrest" to "guest", "standard", "admin";

create or replace function "postgrest"."pre_request"() returns void as $$
declare
  claims jsonb := coalesce(nullif(current_setting('request.jwt.claims', true), ''), '{}')::jsonb;
  claim record;
begin
  -- (claims with names which aren't valid setting names, e.g. allowed-origins, are skipped)
  for claim in select key, value from jsonb_each(claims) where key ~ '^[A-Za-z_][A-Za-z0-9_]*$' loop
    perform set_config(
      'request.jwt.claim.' || claim.key,
      case jsonb_typeof(claim.value) when 'string' then claim.value #>> '{}' else claim.value::text end,
      true
    );
  end loop;
end;
$$ language plpgsql;
grant execute on function "postgrest"."pre_request"() to "guest", "standard", "admin";
