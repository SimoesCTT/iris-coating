use jni::objects::{JClass, JString};
use jni::sys::jstring;
use jni::JNIEnv;
use crate::report;
fn jstr(env: &mut JNIEnv, s: &JString) -> String { env.get_string(s).map(|v| v.into()).unwrap_or_default() }
fn out(env: &mut JNIEnv, s: String) -> jstring { env.new_string(s).map(|v| v.into_raw()).unwrap_or(std::ptr::null_mut()) }
/// args: "preset,design_nm,angle_deg"
#[no_mangle]
pub extern "system" fn Java_com_simoesctt_iris_RustCore_nativeAnalyze(
    mut env: JNIEnv, _c: JClass, args: JString) -> jstring {
    let a = jstr(&mut env, &args);
    let p: Vec<&str> = a.split(',').collect();
    let num = |i: usize, d: f64| p.get(i).and_then(|v| v.trim().parse().ok()).unwrap_or(d);
    out(&mut env, report(num(0, 1.0) as usize, num(1, 550.0), num(2, 0.0)))
}
#[no_mangle]
pub extern "system" fn Java_com_simoesctt_iris_RustCore_nativeVersion(
    mut env: JNIEnv, _c: JClass) -> jstring { out(&mut env, crate::version().into()) }
