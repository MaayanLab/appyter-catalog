{{- define "platform.labels" -}}
app.kubernetes.io/part-of: appyters
app.kubernetes.io/instance: {{ .Release.Name }}
app.kubernetes.io/managed-by: {{ .Release.Service }}
helm.sh/chart: {{ printf "%s-%s" .Chart.Name .Chart.Version }}
{{- end -}}

{{/* selector labels for a component: (dict "root" $ "component" "name") */}}
{{- define "platform.selectorLabels" -}}
app.kubernetes.io/name: {{ .component }}
app.kubernetes.io/instance: {{ .root.Release.Name }}
{{- end -}}

{{/* image for a component's values: (dict "root" $ "image" .Values.x.image) */}}
{{- define "platform.image" -}}
{{- printf "%s:%s" .image.repository (.image.tag | default .root.Chart.AppVersion) -}}
{{- end -}}

{{/* a generated secret value which is kept across upgrades: (dict "root" $ "secret" "name" "key" "key" "value" .Values.x) */}}
{{- define "platform.secretValue" -}}
{{- if .value -}}
{{- .value -}}
{{- else -}}
{{- $existing := lookup "v1" "Secret" .root.Release.Namespace .secret -}}
{{- if and $existing (index $existing.data .key) -}}
{{- index $existing.data .key | b64dec -}}
{{- else -}}
{{- randAlphaNum 32 -}}
{{- end -}}
{{- end -}}
{{- end -}}

{{- define "platform.scheme" -}}
{{- ternary "https" "http" .Values.tls.enabled -}}
{{- end -}}
